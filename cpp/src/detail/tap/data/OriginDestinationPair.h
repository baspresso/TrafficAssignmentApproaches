#ifndef ORIGIN_DESTINATION_PAIR_H
#define ORIGIN_DESTINATION_PAIR_H

#include <vector>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include "Link.h"
#include <memory>

namespace TrafficAssignment {

template <typename T>
class Network;

template <class T>
class OriginDestinationPair;

} // namespace TrafficAssignment

// Include Network.h AFTER class declaration but before method implementations
#include "../core/Network.h"

namespace TrafficAssignment {

/**
 * @brief Manages route assignments and flow distribution for a single origin-destination (O-D) pair.
 *
 * Each OD pair enforces flow conservation: the sum of all route flows equals demand,
 * i.e., sum_r h_r = d_{pq}. See Bar-Gera (2010) Eq. 1, Perederieieva et al. (2015) Eq. 2.
 *
 * Maintains a set of active routes (column generation) and their flow allocations.
 * Routes are added via column generation (shortest path search) and flows are
 * redistributed by shift methods until equilibrium is reached.
 *
 * @tparam T Data type for flow/demand values (e.g., double).
 */
template <class T>
class OriginDestinationPair {
static constexpr T MAX_ROUTE_DELAY = 1e9; ///< Upper bound for route delays (prevents overflow).
public:
  /**
  * @brief Constructs an O-D pair with given parameters.
  * @param origin Origin node ID.
  * @param dest Destination node ID.
  * @param demand Total travel demand (vehicles/hour).
  * @param links Reference to the network's global link list (directly modified!).
  * @param adjacency_list Reference to the network's adjacency list for graph traversal.
  */
  OriginDestinationPair(int origin, int dest, T demand, 
                         Network<T>& network)
        : origin_(origin), dest_(dest), demand_(demand), 
          network_(network) { // Store shared_ptr directly
  }

  ~OriginDestinationPair() = default;

  // Basic getters
  // -------------

  /// @brief Returns total travel demand for this O-D pair.
  T GetDemand() const{
    return demand_;
  }

  /// @brief Returns (origin, destination) node IDs as a pair.
  std::pair <int, int> GetOriginDestination() const {
    return { origin_, dest_ };
  }

  /// @brief Returns the number of active routes.
  int GetRoutesCount() const {
    return routes_.size();
  }

  /// @brief Returns all routes (each represented as a list of link IDs).
  const std::vector<std::vector<int>>& GetRoutes() const {
    return routes_;
  }

  /// @brief Returns flow values for each route.
  const std::vector<T>& GetRoutesFlow() const {
    return routes_flow_;
  }

  /**
   * @brief Returns unique links used by all routes of this O-D pair.
   * @note O(n log n) due to sorting and deduplication.
   */
  std::vector <int> GetUsedLinks() const {
    std::vector <int> used_links;
    for (int i = 0; i < routes_.size(); i++) {
      for (auto now : routes_[i]) {
        used_links.push_back(now);
      }
    }
    std::sort(used_links.begin(), used_links.end());
    used_links.resize(std::unique(used_links.begin(), used_links.end()) - used_links.begin());
    return used_links;
  }

  /**
   * @brief Finds the first route with all zero-capacity links and returns its delay.
   * @return Delay of the first zero-capacity route, or -1 if none exist.
   */
  T GetZeroCapacityRouteDelay() const {
    for (int i = 0; i < this->routes_.size(); i++) {
      if (!Link<T>::CheckNonZeroLinksCapacity(this->network_.links(), this->routes_[i])) {
        return Link<T>::GetLinksDelay(this->network_.links(), this->routes_[i]);
      }
    }
    return -1;
  }

  /// One reusable set of buffers per shift method, shared across OD pairs.
  struct FlowWorkspace {
    explicit FlowWorkspace(std::size_t link_count) : contribution(link_count, T(-1)) {}

    std::vector<T> flows;
    std::vector<int> links;
    std::vector<T> contribution;  // -1 denotes a link outside the current union.
  };

  /// Set explicit route flows using the same projection as a solver shift.
  const std::vector<T>& SetRoutesFlow(std::vector<T> flows) {
    FlowWorkspace work(network_.number_of_links());
    work.flows = std::move(flows);
    SetRoutesFlow(work, false);
    return routes_flow_;
  }

  /// Discard nonpositive flows, then normalize all survivors to OD demand.
  /// A Newton overshoot can rescale a third path, so never clip the step.
  T SetRoutesFlow(FlowWorkspace& work, bool score) {
    auto& next = work.flows;
    if (next.size() != routes_.size()) {
      throw std::invalid_argument("Expected one flow per route");
    }

    T total = 0;
    bool remove = false;
    for (T flow : next) {
      if (flow > 0) total += flow;
      else remove = true;
    }
    if (!(total > 0)) throw std::invalid_argument("All route flows are non-positive");

    bool changed = false;
    for (std::size_t i = 0; i < next.size(); ++i) {
      next[i] = next[i] > 0 ? next[i] * demand_ / total : 0;
      if (next[i] != routes_flow_[i]) changed = true;
    }
    if (!changed && !remove) return 0;

    const T change = changed ? UpdateLinkFlows(work, score) : T(0);
    if (remove) {
      for (std::size_t i = next.size(); i-- > 0;) {
        if (next[i] != 0) continue;
        if (!changed) {
          // A newly added column may still have zero flow. Keep shared keys.
          for (int a : routes_[i]) {
            auto pos = links_flow_.find(a);
            if (pos != links_flow_.end() && pos->second == 0) links_flow_.erase(pos);
          }
        }
        routes_.erase(routes_.begin() + i);
        next.erase(next.begin() + i);
      }
    }
    routes_flow_.swap(next);
    return change;
  }

  // Graph algorithms
  // ----------------

  /**
   * @brief Adds a new route (column generation step) if not already present.
   *
   * Part of the column generation procedure: new shortest paths are added to
   * expand the route set. The first route receives full demand; subsequent
   * routes start with zero flow. See Perederieieva et al. (2015) Fig. 2.
   *
   * @param new_route Ordered list of link IDs from origin to destination.
   * @return True if route was added, false if duplicate.
   */
  bool AddNewRoute(std::vector<int> new_route) {
    // Check for duplicate routes
    for (const auto& existing_route : routes_) {
        if (new_route == existing_route) {
            return false;
        }
    }

    // Add new route with initial zero flow
    routes_.push_back(new_route);
    routes_flow_.push_back(0);

    // Handle first route initialization
    if (routes_.size() == 1) {
        // Assign full demand to the first route
        routes_flow_[0] = demand_;
        // Update network flows and track contributions
        for (int link_id : new_route) {
          network_.SetLinkFlow(link_id, demand_);
          links_flow_[link_id] = demand_;
        }
    }
    else {
        // Initialize new links in the route with zero contribution
        for (int link_id : new_route) {
          if (!links_flow_.count(link_id)) {
            links_flow_[link_id] = 0;
          }
        }
    }

    return true;
  }
  /// @brief Returns the max-min route cost difference (disequilibrium measure).
  /// At user equilibrium, this value approaches zero for all OD pairs.
  T RoutesDelta() const {
    T delay_min = MAX_ROUTE_DELAY, delay_max = 0, delay_route = 0;
    if (routes_.size() > 0) {
      delay_route = Link<T>::GetLinksDelay(network_.links(), routes_[0]);
      delay_min = delay_route;
      delay_max = delay_route;
    }
    for (int i = 1; i < routes_.size(); i++) {
      delay_route = Link<T>::GetLinksDelay(network_.links(), routes_[i]);
      delay_min = std::min(delay_min, delay_route);
      delay_max = std::max(delay_max, delay_route);
    }
    return std::abs(delay_max - delay_min);
  }

  /// @brief Returns the current travel time (delay) for each active route.
  std::vector <T> RoutesDelays() const {
    std::vector <T> routes_delays(routes_.size());
    for (int i = 0; i < routes_.size(); i++) {
      routes_delays[i] = Link<T>::GetLinksDelay(network_.links(), routes_[i]);
    }
    return routes_delays;
  }

  /// @brief Returns true if all active routes contain at least one link with nonzero capacity.
  bool CheckNonZeroCapacityRoutes() const {
    bool fl = true;
    for (int i = 0; i < this->routes_.size(); i++) {
      if (!Link<T>::CheckNonZeroLinksCapacity(network_.links(), this->routes_[i])) {
        fl = false;
      }
    }
    return fl;
  }

  /// @brief Clears all routes and resets link flow contributions to zero.
  void Reset() {
    routes_.clear();
    routes_flow_.clear();
    for (auto& [key, value] : links_flow_) {
      value = 0;
    }
  }
  private:
    T UpdateLinkFlows(FlowWorkspace& work, bool score) {
      // Include paths about to be removed. Their old contributions must also
      // disappear from the network. Preserve first-visit order for scoring.
      work.links.clear();
      for (std::size_t i = 0; i < routes_.size(); ++i) {
        for (int a : routes_[i]) {
          T& value = work.contribution[a];
          if (value < 0) {
            work.links.push_back(a);
            value = 0;
          }
          value += work.flows[i];
        }
      }

      T before = 0, after = 0;
      for (int a : work.links) {
        auto pos = links_flow_.find(a);  // Initialized by AddNewRoute.
        const T value = work.contribution[a];
        if (score) before += network_.links()[a].DelayInteg();
        network_.SetLinkFlow(a, value - pos->second);
        if (score) after += network_.links()[a].DelayInteg();
        if (value == 0) links_flow_.erase(pos);
        else pos->second = value;
        work.contribution[a] = -1;
      }
      return std::abs(before - after);
    }

    // Core data members
    int origin_, dest_; ///< Node IDs for origin and destination
    T demand_;          ///< Total travel demand between O-D
    Network<T>& network_; 
    
    // Route-specific state
    std::vector<std::vector<int>> routes_; ///< Active routes (each is a list of link IDs)
    std::vector<T> routes_flow_;           ///< Flow assigned to each route
    std::unordered_map<int, T> links_flow_; ///< Flow on each link attributed to this O-D pair
  };
}

#endif // ORIGIN_DESTINATION_PAIR_H