#include <chrono>
#include <iomanip>
#include <sstream>
#include <string>

#include "detail/tap/algorithms/route_based/RouteBasedApproach.h"
#include "verify.hpp"

namespace capacity {
using Clock = std::chrono::steady_clock;
using Base = TrafficAssignment::RouteBasedApproach<T>;
constexpr T tolerance = 1e-12L;

struct Result {
    T gap;
    int sweeps;
};

// Keep the production Newton step, route generation and priority rules.
// Check the gap at the starting assignment and after every outer sweep.
class Driver : public Base {
    T gap() {
        const T value = network_.RelativeGap();
        if (!std::isfinite(value)) throw std::runtime_error("Undefined relative gap");
        return value;
    }

public:
    explicit Driver(Net& net) : Base(net, tolerance, "NewtonStep", 1, 600) {}

    Result solve(bool cold) {
        if (cold) {
            Reset();
            InitializeRoutes();
        }
        Result result{gap(), 0};
        if (std::abs(result.gap) <= tolerance) return result;
        // The warm check above must precede the addition of any new routes.
        if (!cold) InitializeRoutes();
        while (result.sweeps < max_iterations_) {
            ResetExpectedDecreases();
            ProcessOrigins();
            ProcessODPairs(false);
            ++result.sweeps;
            result.gap = gap();
            if (std::abs(result.gap) <= tolerance) break;
        }
        return result;
    }
};

// Rows contain ten TNTP fields with one-based endpoints. The dense demand
// matrix and the link array are copied before returning the native handle.
Net build(int n, int z, int m, const double* a, const double* q) {
    if (z <= 0 || n < z || m <= 0 || !a || !q) throw std::invalid_argument("Invalid dimensions");
    std::vector<TrafficAssignment::Link<T>> links;
    std::vector<std::vector<int>> out(n), in(n);
    links.reserve(m);
    for (int i = 0; i < m; ++i, a += 10) {
        for (int j = 0; j < 10; ++j)
            if (!std::isfinite(a[j])) throw std::invalid_argument("Nonfinite link field");
        for (int j : {0, 1})
            if (a[j] < 1 || a[j] > n || a[j] != std::trunc(a[j]))
                throw std::invalid_argument("Invalid link endpoint");
        if (a[2] <= 0 || a[4] < 0 || a[5] < 0 || a[6] < 0 || a[6] > std::numeric_limits<int>::max()
            || a[9] < std::numeric_limits<int>::min() || a[9] > std::numeric_limits<int>::max())
            throw std::invalid_argument("Invalid link parameters");
        const int u = int(a[0]) - 1, v = int(a[1]) - 1;
        links.emplace_back(u, v, a[2], a[3], a[4], a[5], a[6], a[7], a[8], int(a[9]));
        out[u].push_back(i);
        in[v].push_back(i);
    }
    std::vector<std::vector<T>> demand(z);
    for (auto& row : demand) {
        row.assign(q, q + z);
        for (T value : row)
            if (!std::isfinite(value) || value < 0) throw std::invalid_argument("Invalid demand");
        q += z;
    }
    return Net("capacity", n, z, std::move(links), std::move(demand), std::move(out), std::move(in));
}

struct State {
    Net net;
    Driver driver;
    std::string report;

    State(int n, int z, int m, const double* a, const double* q)
        : net(build(n, z, m, a, q)), driver(net) {}

    void run(bool cold, int m, const double* source, const double* target) {
        auto& links = net.mutable_links();
        if (m != net.number_of_links() || !source || !target)
            throw std::invalid_argument("Invalid capacity vectors");
        for (int i = 0; i < m; ++i) {
            if (links[i].capacity != source[i]) throw std::invalid_argument("Source capacity mismatch");
            if (!std::isfinite(target[i]) || target[i] <= 0) throw std::invalid_argument("Invalid target");
        }

        const auto start = Clock::now();
        for (int i = 0; i < m; ++i) links[i].capacity = target[i];
        const auto result = driver.solve(cold);
        const double seconds = std::chrono::duration<double>(Clock::now() - start).count();

        // All checks and serialization are outside the measured interval.
        for (int i = 0; i < m; ++i)
            if (links[i].capacity != target[i]) throw std::runtime_error("Target capacity mismatch");
        const auto v = verify(net);
        const T tstt = net.TotalTravelTime(), objective = net.ObjectiveFunction();
        if (!std::isfinite(tstt) || !std::isfinite(objective) || tstt <= 0 || objective <= 0 ||
            std::abs(v.tstt / tstt - 1) >= tolerance || std::abs(v.objective / objective - 1) >= tolerance)
            throw std::runtime_error("Invalid travel time or objective");
        const bool ok = std::max(std::abs(result.gap), std::abs(v.gap)) <= tolerance;
        std::ostringstream s;
        s << std::setprecision(20)
          << R"({"status":")" << (ok ? "ok" : "gap_failed") << R"(","seconds":)" << seconds
          << R"(,"sweeps":)" << result.sweeps << R"(,"gap":)" << result.gap
          << R"(,"independent_gap":)" << v.gap << R"(,"routes":)" << v.routes
          << R"(,"tstt":)" << tstt << R"(,"objective":)" << objective
          << R"(,"independent_tstt":)" << v.tstt << R"(,"independent_objective":)" << v.objective
          << R"(,"od_error":)" << v.od_error << R"(,"flow_error":)" << v.flow_error
          << R"(,"balance":)" << v.balance << R"(,"cost_error":)" << v.cost_error
          << R"(,"min_flow":)" << v.min_flow << '}';
        report = s.str();
    }
};
} // namespace capacity

extern "C" void* create(int n, int z, int m, const double* a, const double* q) {
    try { return new capacity::State(n, z, m, a, q); }
    catch (...) { return nullptr; }
}

extern "C" void destroy(void* handle) {
    delete static_cast<capacity::State*>(handle);
}

extern "C" const char* replay(void* handle, int cold, int m, const double* source, const double* target) {
    auto* state = static_cast<capacity::State*>(handle);
    if (!state || (cold != 0 && cold != 1)) return "ERROR Invalid replay request";
    try { state->run(cold, m, source, target); }
    catch (const std::exception& e) { state->report = std::string("ERROR ") + e.what(); }
    catch (...) { return "ERROR Native replay failed"; }
    return state->report.c_str();
}
