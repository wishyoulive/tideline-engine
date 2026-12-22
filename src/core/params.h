#pragma once
#include <string>
#include <vector>
#include <functional>
#include <map>

namespace tl {

struct Param {
    std::string path;
    double value = 0.0;
    double defaultValue = 0.0;
    double softMin = 0.0, softMax = 0.0;
    std::string unit;
    std::string desc;
};

// Typed, introspectable parameter registry. Every tunable/sim constant lives here so
// the console, mods, Creator and scripts can read/write it at runtime without recompiling.
class Params {
public:
    static Params& I();
    void define(const std::string& path, double value, const std::string& unit,
                const std::string& desc, double softMin = -1e300, double softMax = 1e300);
    bool exists(const std::string& path) const;
    double get(const std::string& path, double fallback = 0.0) const;
    float getf(const std::string& path, float fallback = 0.0f) const { return (float)get(path, fallback); }
    // Returns false if unknown. Clamps only if clamp=true; extreme values are otherwise passed through.
    bool set(const std::string& path, double v, bool clamp = false);
    void reset(const std::string& path);
    void resetAll();
    const Param* find(const std::string& path) const;
    std::vector<const Param*> list(const std::string& prefix = "") const;
    // Execute a console/text command. Returns human-readable output (possibly multi-line).
    std::string exec(const std::string& line);
    // Evaluate arithmetic expression with + - * / ^ () and common functions; unknown words -> 0.
    static bool evalExpr(const std::string& text, double& out);
    // Hooks invoked after a param changes (e.g. sky rebuild, shadow resize request).
    void onSet(std::function<void(const std::string&, double)> cb) { callbacks.push_back(std::move(cb)); }
    std::vector<std::string> log; // console transcript
private:
    std::map<std::string, Param> map;
    std::vector<std::function<void(const std::string&, double)>> callbacks;
};

} // namespace tl
