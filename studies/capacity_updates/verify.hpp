#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "detail/tap/core/Network.h"

namespace capacity {
using T = long double;
using Net = TrafficAssignment::Network<T>;

struct Validation {
    T gap, tstt, objective, od_error, flow_error, balance, cost_error, min_flow;
    std::size_t routes;
};

inline Validation verify(const Net& net) {
    const int n = net.number_of_nodes(), m = net.number_of_links();
    const T inf = std::numeric_limits<T>::infinity();
    Validation result{};
    result.min_flow = inf;
    std::vector<T> balance(n), reconstructed(m), cost(m);
    std::vector<int> offsets(n + 1);

    // Build a separate directed graph, retaining parallel and zero-cost arcs.
    // Only the discrepancy check reads the solver's cost evaluation.
    for (int i = 0; i < m; ++i) {
        const auto& a = net.links()[i];
        if (a.init < 0 || a.init >= n || a.term < 0 || a.term >= n ||
            !std::isfinite(a.flow) || !std::isfinite(a.capacity) || a.capacity <= 0 ||
            !std::isfinite(a.free_flow_time) || a.free_flow_time < 0 ||
            !std::isfinite(a.b) || a.b < 0 || !std::isfinite(a.power) || a.power < 0)
            throw std::runtime_error("Invalid link in assignment validation");
        ++offsets[a.init + 1];
        const T x = a.flow;
        const T ratio = std::max(T(0), x) / a.capacity;
        const T congestion = a.b == 0 ? 0 : a.b * std::pow(ratio, a.power);
        cost[i] = a.free_flow_time * (1 + congestion);
        const T reported = a.Delay();
        if (!std::isfinite(cost[i]) || !std::isfinite(reported))
            throw std::runtime_error("Nonfinite link cost");
        result.cost_error = std::max(result.cost_error, std::abs(cost[i] - reported));
        result.min_flow = std::min(result.min_flow, x);
        result.tstt += x * cost[i];
        result.objective += x * a.free_flow_time * (1 + congestion / (a.power + 1));
        balance[a.init] += x;
        balance[a.term] -= x;
    }
    for (int u = 0; u < n; ++u) offsets[u + 1] += offsets[u];
    auto cursor = offsets;
    struct Arc { int to; T weight; };
    std::vector<Arc> arcs(m);
    for (int i = 0; i < m; ++i) {
        const auto& a = net.links()[i];
        arcs[cursor[a.init]++] = {a.term, cost[i]};
    }

    // Rebuild link totals from paths, independently of the OD contribution maps.
    std::vector<std::size_t> seen(n);
    std::size_t stamp = 0;
    for (const auto& od : net.od_pairs()) {
        const auto [s, t] = od.GetOriginDestination();
        const T q = od.GetDemand();
        const auto& paths = od.GetRoutes();
        result.routes += paths.size();
        const auto& flows = od.GetRoutesFlow();
        if (s < 0 || s >= n || t < 0 || t >= n || !std::isfinite(q) || q <= 0 ||
            paths.size() != flows.size())
            throw std::runtime_error("Invalid demand or route vector");
        if (s != t) {
            balance[s] -= q;
            balance[t] += q;
        }
        T total = 0;
        for (std::size_t i = 0; i < paths.size(); ++i) {
            if (!std::isfinite(flows[i]) || flows[i] < 0)
                throw std::runtime_error("Invalid route flow");
            int u = s;
            seen[u] = ++stamp;
            for (int id : paths[i]) {
                if (id < 0 || id >= m || net.links()[id].init != u)
                    throw std::runtime_error("Discontinuous route or invalid link index");
                u = net.links()[id].term;
                if (seen[u] == stamp) throw std::runtime_error("Cyclic route");
                seen[u] = stamp;
                reconstructed[id] += flows[i];
            }
            if (u != t) throw std::runtime_error("Wrong route destination");
            total += flows[i];
        }
        result.od_error = std::max(result.od_error, std::abs(total - q));
    }
    for (int i = 0; i < m; ++i)
        result.flow_error = std::max(result.flow_error, std::abs(reconstructed[i] - net.links()[i].flow));
    for (T residual : balance) {
        if (!std::isfinite(residual)) throw std::runtime_error("Nonfinite node balance");
        result.balance = std::max(result.balance, std::abs(residual));
    }

    // One reusable heap per validation. Stop each search at the last demanded
    // destination and consume each target once, including the source itself.
    using Label = std::pair<T, int>;
    std::vector<Label> heap;
    std::vector<T> distance(n), target(n);
    T shortest = 0;
    for (int s = 0; s < net.number_of_zones(); ++s) {
        const auto& destinations = net.origin_info()[s];
        auto remaining = destinations.size();
        if (!remaining) continue;
        for (const auto& [t, id] : destinations) target[t] = net.od_pairs()[id].GetDemand();
        std::fill(distance.begin(), distance.end(), inf);
        distance[s] = 0;
        heap.clear();
        heap.emplace_back(0, s);
        while (!heap.empty()) {
            std::pop_heap(heap.begin(), heap.end(), std::greater<>());
            const auto [d, u] = heap.back();
            heap.pop_back();
            if (d != distance[u]) continue;
            if (target[u] > 0) {
                shortest += target[u] * d;
                target[u] = 0;
                if (--remaining == 0) break;
            }
            for (int i = offsets[u]; i < offsets[u + 1]; ++i) {
                const auto& [v, w] = arcs[i];
                const T next = d + w;
                if (next >= distance[v]) continue;
                distance[v] = next;
                heap.emplace_back(next, v);
                std::push_heap(heap.begin(), heap.end(), std::greater<>());
            }
        }
        if (remaining) throw std::runtime_error("Unreachable positive-demand destination");
    }
    if (result.tstt <= 0) throw std::runtime_error("Undefined relative gap with nonpositive TSTT");
    result.gap = 1 - shortest / result.tstt;
    for (T x : {result.gap, result.tstt, result.objective, result.od_error, result.flow_error,
                result.balance, result.cost_error, result.min_flow})
        if (!std::isfinite(x)) throw std::runtime_error("Nonfinite assignment validation result");
    return result;
}
} // namespace capacity
