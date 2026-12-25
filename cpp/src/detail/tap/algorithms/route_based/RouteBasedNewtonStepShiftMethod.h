#ifndef ROUTE_BASED_NEWTON_STEP_SHIFT_METHOD_H
#define ROUTE_BASED_NEWTON_STEP_SHIFT_METHOD_H

#include "RouteBasedShiftMethod.h"
#include <cmath>
#include <cstddef>
#include <vector>

namespace TrafficAssignment {
  /// Newton transfer from the most expensive route to the cheapest.
  /// See Perederieieva et al. (2015) Eq. 14, Section 4.4.3.
  template <typename T>
  class RouteBasedNewtonStepShiftMethod : public RouteBasedShiftMethod<T> {
  public:
    explicit RouteBasedNewtonStepShiftMethod(Network<T>& network)
        : RouteBasedShiftMethod<T>(network), marks_(network.number_of_links(), 0) {}

  private:
    static constexpr T computational_threshold_ = 1e-10;
    std::vector<unsigned char> marks_;

    void ProposeFlows(const OriginDestinationPair<T>& od, std::vector<T>& flows) override {
      const auto& routes = od.GetRoutes();
      const auto& links = this->network_.links();
      std::size_t cheap = 0, expensive = 0;
      T minimum = Link<T>::GetLinksDelay(links, routes[0]);
      T maximum = minimum;
      for (std::size_t i = 1; i < routes.size(); ++i) {
        const T delay = Link<T>::GetLinksDelay(links, routes[i]);
        if (delay < minimum) {
          minimum = delay;
          cheap = i;
        }
        if (delay > maximum) {
          maximum = delay;
          expensive = i;
        }
      }
      if (maximum - minimum < computational_threshold_) return;

      const T amount = NewtonAmount(routes[cheap], routes[expensive]);
      flows[cheap] += amount;
      flows[expensive] -= amount;
    }

    T NewtonAmount(const std::vector<int>& cheap, const std::vector<int>& expensive) {
      // Shared links cancel. Accumulate the exclusive branches in path order
      // and clear only the markers used by this pair of simple paths.
      for (int a : cheap) marks_[a] = 1;
      for (int a : expensive) {
        if (marks_[a]) marks_[a] = 2;
      }

      const auto& links = this->network_.links();
      T cheap_cost = 0, expensive_cost = 0, derivative = 0;
      for (int a : cheap) {
        if (marks_[a] == 2) continue;
        marks_[a] = 0;
        cheap_cost += links[a].Delay(links[a].flow);
        derivative += links[a].DelayDer(links[a].flow);
      }
      for (int a : expensive) {
        if (marks_[a] == 2) {
          marks_[a] = 0;
          continue;
        }
        expensive_cost += links[a].Delay(links[a].flow);
        derivative += links[a].DelayDer(links[a].flow);
      }
      return derivative == 0 ? T(0) : std::abs(cheap_cost - expensive_cost) / derivative;
    }
  };
}

#endif // ROUTE_BASED_NEWTON_STEP_SHIFT_METHOD_H
