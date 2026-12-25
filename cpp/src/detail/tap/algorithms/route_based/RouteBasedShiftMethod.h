#ifndef ROUTE_BASED_SHIFT_METHOD_H
#define ROUTE_BASED_SHIFT_METHOD_H

#include <vector>
#include "../../core/Network.h"

namespace TrafficAssignment {
  /// Path-based shift methods propose flows. The OD pair owns projection and
  /// the corresponding update of aggregate link flows.
  template <typename T>
  class RouteBasedShiftMethod {
  public:
    explicit RouteBasedShiftMethod(Network<T>& network)
        : network_(network), workspace_(network.number_of_links()) {}

    virtual ~RouteBasedShiftMethod() = default;

    /// Return the absolute change in objective when needed for queue priority.
    T FlowShift(int od_index, bool score) {
      auto& od = network_.mutable_od_pairs()[od_index];
      // A previous pass over the same queue may have removed a route.
      if (od.GetRoutesCount() < 2) return 0;

      workspace_.flows = od.GetRoutesFlow();
      ProposeFlows(od, workspace_.flows);
      // Even a zero step must project and discard unused new columns.
      return od.SetRoutesFlow(workspace_, score);
    }

  protected:
    Network<T>& network_;

  private:
    virtual void ProposeFlows(const OriginDestinationPair<T>& od, std::vector<T>& flows) = 0;

    // Flow shifts are serial, including after a parallel route search.
    typename OriginDestinationPair<T>::FlowWorkspace workspace_;
  };
}

#endif
