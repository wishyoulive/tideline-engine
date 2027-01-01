#pragma once
#include <algorithm>
#include <array>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <mutex>
#include <random>
#include <streambuf>
#include <string>
#include <utility>
#include <vector>
#include <fcntl.h>
#include <sys/stat.h>
#ifdef _WIN32
#include <io.h>
#include <share.h>
#else
#include <unistd.h>
#endif

namespace tl::region_storage {

// Both staging files and the paging file are created exclusively. An
// existing path (including a link) must never be opened for writing.
struct File {
    std::FILE* handle=nullptr;
    std::filesystem::path pending;
    File()=default;
    File(const File&)=delete;
    ~File(){
        if(handle) std::fclose(handle);
        if(!pending.empty()){
            std::error_code ec;
            std::filesystem::remove(pending,ec);
        }
    }
    bool create(const std::filesystem::path& dir,bool scratch){
        std::random_device entropy;
        for(int attempt=0;attempt<8;++attempt){
            auto name=dir/(".tideline-"+std::to_string(entropy())+"-"+std::to_string(entropy())+".tmp");
#ifdef _WIN32
            int fd=-1;
            int mode=_O_CREAT|_O_EXCL|_O_RDWR|_O_BINARY|_O_NOINHERIT;
            int err=_wsopen_s(&fd,name.c_str(),mode|(scratch?_O_TEMPORARY:0),_SH_DENYRW,_S_IREAD|_S_IWRITE);
            if(err==EEXIST) continue;
            if(err) return false;
            if(!scratch) pending=std::move(name);
            handle=_fdopen(fd,"w+b");
            if(!handle) _close(fd);
#else
            int fd=::open(name.c_str(),O_CREAT|O_EXCL|O_RDWR|O_CLOEXEC,0600);
            if(fd<0 && errno==EEXIST) continue;
            if(fd<0) return false;
            pending=std::move(name);
            if(scratch){
                if(::unlink(pending.c_str())!=0){ ::close(fd); return false; }
                pending.clear();
            }
            handle=::fdopen(fd,"w+b");
            if(!handle) ::close(fd);
#endif
            return handle!=nullptr;
        }
        return false;
    }
    bool publish(const std::filesystem::path& path){
        if(std::fflush(handle)!=0) return false;
#ifdef _WIN32
        if(_commit(_fileno(handle))!=0) return false;
#else
        if(::fsync(::fileno(handle))!=0) return false;
#endif
        int rc=std::fclose(handle);
        handle=nullptr;
        if(rc!=0) return false;
        std::error_code ec;
        std::filesystem::rename(pending,path,ec);
        if(ec) return false;
        pending.clear();
        return true;
    }
};

// One anonymous backing file per session, even on long routes. Reuse
// fixed-size pages when a region is visited again. Copies retain their
// own references to immutable records, so a fork can evolve independently.
constexpr size_t pageBytes=65536;
struct Store {
    File file;
    std::mutex mutex;
    std::vector<uint64_t> freePages;
    uint64_t pageCount=0;

    bool seek(uint64_t page){
        if(page>INT64_MAX/pageBytes) return false;
        std::clearerr(file.handle);
#ifdef _WIN32
        return _fseeki64(file.handle,int64_t(page*pageBytes),SEEK_SET)==0;
#else
        return ::fseeko(file.handle,off_t(page*pageBytes),SEEK_SET)==0;
#endif
    }
    bool write(std::vector<uint64_t>& slots,const char* bytes,size_t count){
        std::lock_guard guard(mutex);
        // Returning a slot from a destructor must never allocate.
        if(freePages.empty()){
            if(pageCount==freePages.capacity()) freePages.reserve(2*pageCount+16);
            slots.push_back(pageCount);
            ++pageCount;
        } else {
            slots.push_back(freePages.back());
            freePages.pop_back();
        }
        return seek(slots.back()) && std::fwrite(bytes,1,count,file.handle)==count &&
               std::fflush(file.handle)==0;
    }
    bool read(uint64_t page,char* bytes,size_t count){
        std::lock_guard guard(mutex);
        return seek(page) && std::fread(bytes,1,count,file.handle)==count;
    }
    void release(const std::vector<uint64_t>& slots){
        std::lock_guard guard(mutex);
        freePages.insert(freePages.end(),slots.begin(),slots.end());
    }
};

struct Record {
    std::shared_ptr<Store> backing;
    std::vector<uint64_t> pages;
    uint64_t bytes=0;
    uint32_t check=0;
    bool chemistry=false; // active carbonate block requires the v19 region layout
    bool carried=false; // v20 adds a hand-transfer budget before the region
    explicit Record(std::shared_ptr<Store> s):backing(std::move(s)){}
    Record(const Record&)=delete;
    ~Record(){ backing->release(pages); }
};

// Adapt the existing field serializer to a staged checkpoint or to a
// single immutable scratch record without buffering a whole region.
class Output final : public std::streambuf {
    std::array<char,pageBytes> buf;
    Record* record=nullptr;
    std::FILE* file=nullptr;
    int sync() override {
        size_t n=size_t(pptr()-pbase());
        if(!n) return 0;
        if(record){
            if(!record->backing->write(record->pages,buf.data(),n)) return -1;
            record->bytes+=n;
        } else if(std::fwrite(buf.data(),1,n,file)!=n) return -1;
        setp(buf.data(),buf.data()+buf.size());
        return 0;
    }
    int_type overflow(int_type c) override {
        if(sync()) return traits_type::eof();
        if(!traits_type::eq_int_type(c,traits_type::eof())) sputc(traits_type::to_char_type(c));
        return traits_type::not_eof(c);
    }
public:
    explicit Output(Record& r):record(&r){setp(buf.data(),buf.data()+buf.size());}
    explicit Output(std::FILE* f):file(f){setp(buf.data(),buf.data()+buf.size());}
};

class Input final : public std::streambuf {
    std::array<char,pageBytes> buf;
    const Record& record;
    uint64_t consumed=0;
    int_type underflow() override {
        if(consumed>=record.bytes || consumed/pageBytes>=record.pages.size()) return traits_type::eof();
        size_t n=size_t(std::min<uint64_t>(pageBytes,record.bytes-consumed));
        if(!record.backing->read(record.pages[consumed/pageBytes],buf.data(),n))
            return traits_type::eof();
        consumed+=n;
        setg(buf.data(),buf.data(),buf.data()+n);
        return traits_type::to_int_type(*gptr());
    }
public:
    explicit Input(const Record& r):record(r){}
};

} // namespace tl::region_storage
