#pragma once
#include "core/params.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <locale>
#include <map>
#include <sstream>

namespace tl {

// Packs contain data only. Validate the whole file before applying overrides so
// a damaged pack cannot leave the registry in a partially updated state.
inline bool loadPack(const std::string& path, Params& params) {
    std::ifstream file(path);
    file.imbue(std::locale::classic());
    std::string line;
    if (!std::getline(file,line)) return false;
    if (!line.empty() && line.back()=='\r') line.pop_back();
    if (line!="tideline-pack 1") return false;
    std::map<std::string,double> edits;
    while (std::getline(file,line)) {
        if (!line.empty() && line.back()=='\r') line.pop_back();
        if (line.empty() || line[0]=='#') continue;
        std::istringstream row(line);
        row.imbue(std::locale::classic());
        std::string name, extra;
        double value;
        if (!(row>>name>>value) || (row>>extra) || !std::isfinite(value)) return false;
        auto* p = params.find(name);
        if (!p || value<p->softMin || value>p->softMax || !edits.emplace(name,value).second)
            return false;
    }
    if (!file.eof() || edits.empty()) return false;
    for (const auto& [name,value]:edits) params.set(name,value,true);
    return true;
}

inline bool exportPack(const std::string& path, const Params& params) {
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text << "tideline-pack 1\n" << std::setprecision(17);
    for (auto p : params.list()) {
        if(!std::isfinite(p->value) || p->value<p->softMin || p->value>p->softMax) return false;
        text << p->path << " " << p->value << "\n";
    }
    std::ofstream out(path);
    out << text.str();
    out.close();
    return bool(out);
}

} // namespace tl
