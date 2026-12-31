#pragma once
#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <exception>
#include <functional>
#include <mutex>
#include <system_error>
#include <thread>
#include <vector>

namespace tl::phys {

// A single producer dispatches a batch and participates in it. Every call
// joins the batch before returning, so captures and span data can stay local.
// Jobs must own disjoint outputs. Do reductions in index order on the caller.
class RangeWorkers {
    using Task=std::function<void(int,int)>;
    std::vector<std::thread> workers;
    std::mutex mutex;
    std::condition_variable start,done;
    const Task* task=nullptr;
    int total=0, pending=0;
    uint64_t generation=0;
    bool stop=false;
    std::exception_ptr failure;

    void run(int id) noexcept {
        const int a=int(int64_t(total)*id/size());
        const int b=int(int64_t(total)*(id+1)/size());
        if(a==b) return;
        try { (*task)(a,b); }
        catch(...){
            std::lock_guard lock(mutex);
            if(!failure) failure=std::current_exception();
        }
    }
    void loop(int id){
        uint64_t seen=0;
        std::unique_lock lock(mutex);
        for(;;){
            start.wait(lock,[&]{return stop || generation!=seen;});
            if(stop) return;
            seen=generation;
            lock.unlock();
            run(id);
            lock.lock();
            if(--pending==0) done.notify_one();
        }
    }
public:
    explicit RangeWorkers(int threads){
        workers.reserve(std::clamp(threads,1,32)-1);
        for(int id=1;id<std::min(threads,32);++id){
            try { workers.emplace_back([this,id]{loop(id);}); }
            catch(const std::system_error&){ break; } // continue with available CPUs
        }
    }
    RangeWorkers(const RangeWorkers&)=delete;
    RangeWorkers& operator=(const RangeWorkers&)=delete;
    ~RangeWorkers(){
        { std::lock_guard lock(mutex); stop=true; }
        start.notify_all();
        for(auto& thread:workers) thread.join();
    }
    int size() const { return 1+int(workers.size()); }

    void parallelFor(int count,const Task& fn){
        if(size()==1 || count<2){ fn(0,count); return; }
        {
            std::lock_guard lock(mutex);
            task=&fn;
            total=count;
            pending=size()-1;
            failure=nullptr;
            ++generation;
        }
        start.notify_all();
        run(0);
        std::unique_lock lock(mutex);
        done.wait(lock,[&]{return pending==0;});
        task=nullptr;
        if(failure) std::rethrow_exception(failure);
    }

    // Dynamic distribution for heterogeneous work such as different species
    // and canopy sizes. Each chunk has its own deterministic output slot.
    template<class Fn> void chunks(int count,const Fn& fn){
        std::atomic<int> next{0};
        parallelFor(count,[&](int,int){
            for(int i=next.fetch_add(1,std::memory_order_relaxed);i<count;
                    i=next.fetch_add(1,std::memory_order_relaxed)) fn(i);
        });
    }
};

} // namespace tl::phys
