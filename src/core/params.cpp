#include "core/params.h"
#include <sstream>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <algorithm>

namespace tl {

Params& Params::I(){ static Params p; return p; }

void Params::define(const std::string& path, double value, const std::string& unit,
                    const std::string& desc, double softMin, double softMax){
    Param p; p.path=path; p.value=value; p.defaultValue=value; p.unit=unit; p.desc=desc;
    p.softMin=softMin; p.softMax=softMax;
    map[path]=p;
}
bool Params::exists(const std::string& path) const { return map.count(path)!=0; }
const Param* Params::find(const std::string& path) const { auto it=map.find(path); return it==map.end()?nullptr:&it->second; }
double Params::get(const std::string& path, double fallback) const { auto it=map.find(path); return it==map.end()?fallback:it->second.value; }

bool Params::set(const std::string& path, double v, bool clamp){
    auto it=map.find(path);
    if(it==map.end()) return false;
    Param& p=it->second;
    if(clamp && p.softMin > -1e299) v=std::max(v,p.softMin);
    if(clamp && p.softMax <  1e299) v=std::min(v,p.softMax);
    p.value=v;
    for(auto& cb:callbacks) cb(path,v);
    return true;
}
void Params::reset(const std::string& path){
    auto it=map.find(path); if(it==map.end()) return;
    it->second.value=it->second.defaultValue;
    for(auto& cb:callbacks) cb(path,it->second.value);
}
void Params::resetAll(){ for(auto& kv:map){ kv.second.value=kv.second.defaultValue; for(auto& cb:callbacks) cb(kv.first,kv.second.value); } }

std::vector<const Param*> Params::list(const std::string& prefix) const {
    std::vector<const Param*> r;
    for(auto& kv:map) if(prefix.empty() || kv.first.rfind(prefix,0)==0) r.push_back(&kv.second);
    return r;
}

// ------------------ expression parser ------------------
namespace {
struct Expr {
    const std::string& s; size_t i=0; bool ok=true;
    explicit Expr(const std::string& str):s(str){}
    void ws(){ while(i<s.size() && std::isspace((unsigned char)s[i])) i++; }
    double parse(){
        double v=parseSum(); ws();
        return v;
    }
    double parseSum(){
        double v=parseProd();
        for(;;){ ws(); if(i<s.size() && (s[i]=='+'||s[i]=='-')){ char op=s[i++]; double r=parseProd(); v = op=='+'? v+r : v-r; } else break; }
        return v;
    }
    double parseProd(){
        double v=parsePow();
        for(;;){ ws(); if(i<s.size() && (s[i]=='*'||s[i]=='/')){
            char op=s[i++]; double r=parsePow();
            if(op=='*') v*=r; else v = (r!=0)? v/r : 0;
        } else break; }
        return v;
    }
    double parsePow(){
        double v=parseUnary();
        ws();
        if(i<s.size() && s[i]=='^'){ i++; double r=parsePow(); v=std::pow(v,r); }
        return v;
    }
    double parseUnary(){
        ws();
        if(i<s.size() && s[i]=='-'){ i++; return -parseUnary(); }
        if(i<s.size() && s[i]=='+'){ i++; return parseUnary(); }
        return parseAtom();
    }
    double parseAtom(){
        ws();
        if(i>=s.size()) return 0;
        if(s[i]=='('){ i++; double v=parseSum(); ws(); if(i<s.size() && s[i]==')') i++; return v; }
        if(std::isdigit((unsigned char)s[i]) || s[i]=='.'){
            size_t st=i;
            while(i<s.size() && (std::isdigit((unsigned char)s[i]) || s[i]=='.')) i++;
            if(i<s.size() && (s[i]=='e'||s[i]=='E')){
                size_t save=i; i++;
                if(i<s.size() && (s[i]=='+'||s[i]=='-')) i++;
                if(i<s.size() && std::isdigit((unsigned char)s[i])){ while(i<s.size() && std::isdigit((unsigned char)s[i])) i++; }
                else i=save;
            }
            try { return std::stod(s.substr(st,i-st)); } catch(...) { return 0; }
        }
        if(std::isalpha((unsigned char)s[i]) || s[i]=='_'){
            size_t st=i;
            while(i<s.size() && (std::isalnum((unsigned char)s[i]) || s[i]=='_' || s[i]=='.')) i++;
            std::string id=s.substr(st,i-st);
            ws();
            if(i<s.size() && s[i]=='('){
                i++; std::vector<double> args;
                ws();
                if(i<s.size() && s[i]==')') i++;
                else {
                    for(;;){ args.push_back(parseSum()); ws(); if(i<s.size() && s[i]==','){ i++; continue; } if(i<s.size() && s[i]==')') i++; break; }
                }
                auto A=[&](size_t k,double d=0){ return k<args.size()?args[k]:d; };
                if(id=="sin") return std::sin(A(0));
                if(id=="cos") return std::cos(A(0));
                if(id=="tan") return std::tan(A(0));
                if(id=="sqrt") return std::sqrt(std::max(0.0,A(0)));
                if(id=="abs") return std::fabs(A(0));
                if(id=="exp") return std::exp(A(0));
                if(id=="log") return std::log(std::max(1e-300,A(0)));
                if(id=="pow") return std::pow(A(0),A(1));
                if(id=="min") return std::min(A(0),A(1));
                if(id=="max") return std::max(A(0),A(1));
                if(id=="clamp") return std::min(std::max(A(0),A(1)),A(2));
                if(id=="pi") return 3.14159265358979323846;
                return 0;
            }
            if(id=="pi") return 3.14159265358979323846;
            if(id=="e") return 2.71828182845904523536;
            // Unit suffixes ignored (N, J, m, kg, s, K, Pa, V, A, W ...) if standing alone after a number.
            if(id=="N"||id=="J"||id=="m"||id=="kg"||id=="s"||id=="K"||id=="Pa"||id=="W"||id=="V"||id=="A"||id=="Hz"||id=="C"||id=="rad"||id=="deg") return 1.0;
            double pv=Params::I().get(id, 0.0);
            return pv;
        }
        i++;
        return 0;
    }
};
} // namespace

bool Params::evalExpr(const std::string& text, double& out){
    // strip unit suffix words for forms like "1e20 N" by letting parser skip unknown identifiers.
    Expr e(text);
    double v=e.parse();
    out=v; return std::isfinite(v);
}

static std::string fmtNum(double v){
    char buf[64];
    if(v!=0 && (std::fabs(v)>=1e7 || std::fabs(v)<1e-4)) snprintf(buf,sizeof buf,"%.6g",v);
    else snprintf(buf,sizeof buf,"%.6f",v);
    std::string s=buf;
    // trim trailing zeros
    if(s.find('.')!=std::string::npos && s.find('e')==std::string::npos){
        while(!s.empty() && s.back()=='0') s.pop_back();
        if(!s.empty() && s.back()=='.') s.pop_back();
    }
    return s;
}

std::string Params::exec(const std::string& line){
    std::string l=line;
    while(!l.empty() && std::isspace((unsigned char)l.front())) l.erase(l.begin());
    while(!l.empty() && std::isspace((unsigned char)l.back())) l.pop_back();
    if(l.empty()) return "";
    std::istringstream ss(l);
    std::string cmd; ss>>cmd;
    std::string rest; std::getline(ss,rest);
    while(!rest.empty() && std::isspace((unsigned char)rest.front())) rest.erase(rest.begin());
    std::string out;
    if(cmd=="help"){
        out = "commands: list [prefix] | get <path> | set <path> <expr> | describe <path> | reset <path>|all | eval <expr> | params";
    } else if(cmd=="list" || cmd=="params"){
        auto v=list(rest);
        for(auto p:v){
            out += p->path + " = " + fmtNum(p->value) + (p->unit.empty()?"":" "+p->unit);
            if(!p->desc.empty()) out += "  # " + p->desc;
            out += "\n";
        }
    } else if(cmd=="get"){
        auto p=find(rest);
        if(!p) out="error: unknown param '"+rest+"'";
        else out=p->path+" = "+fmtNum(p->value)+(p->unit.empty()?"":" "+p->unit);
    } else if(cmd=="describe"){
        auto p=find(rest);
        if(!p) out="error: unknown param '"+rest+"'";
        else {
            out = p->path+"  ["+p->unit+"]  default="+fmtNum(p->defaultValue)+"  current="+fmtNum(p->value)+"\n  "+p->desc;
            if(p->softMin>-1e299 || p->softMax<1e299) out += "\n  soft range: "+fmtNum(p->softMin)+" .. "+fmtNum(p->softMax);
        }
    } else if(cmd=="set"){
        size_t sp=rest.find_first_of(" \t");
        if(sp==std::string::npos){ out="usage: set <path> <expr>"; }
        else {
            std::string path=rest.substr(0,sp);
            std::string val=rest.substr(sp+1);
            double v; bool ok=evalExpr(val,v);
            if(!exists(path)) out="error: unknown param '"+path+"'";
            else if(!ok || !std::isfinite(v)) out="error: invalid value '"+val+"'";
            else {
                const Param* p=find(path);
                set(path,v,false);
                out = path+" = "+fmtNum(v)+(p->unit.empty()?"":" "+p->unit);
                if(p && (v<p->softMin || v>p->softMax)){
                    out += "  (warning: outside nominal range "+fmtNum(p->softMin)+" .. "+fmtNum(p->softMax)+"; extreme regimes may need higher solver fidelity)";
                }
            }
        }
    } else if(cmd=="reset"){
        if(rest=="all"){ resetAll(); out="all parameters reset"; }
        else if(exists(rest)){ reset(rest); out=rest+" reset to "+fmtNum(get(rest)); }
        else out="error: unknown param '"+rest+"'";
    } else if(cmd=="eval"){
        double v; if(evalExpr(rest,v)) out=fmtNum(v); else out="error: invalid expression";
    } else {
        out="unknown command '"+cmd+"' (try help)";
    }
    return out;
}

} // namespace tl
