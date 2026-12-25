#include <traffic_assignment/solve.hpp>
#include "detail/access.hpp"
#include "detail/tap/algorithms/route_based/RouteBasedNewtonStepShiftMethod.h"

#include <cmath>
#include <numeric>
#include <stdexcept>

namespace ta = traffic_assignment;
using T = ta::Real;

void Require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

void CheckStep(bool overshoot, const std::vector<T>& initial, const std::vector<T>& expected) {
  // All paths use 0->2. The active branches are direct, via 3 and via 4.
  // Ordinary costs, excluding the prefix, are 1+x, 1+y and 4. For an
  // overshoot, use 10+x, 2 and 6, so the donor's step exceeds its flow.
  ta::NetworkData data;
  data.name = "Three paths";
  data.number_of_zones = 2;
  data.number_of_nodes = 5;
  data.demand = {{0,10}, {0,0}};
  data.links = {{0,2,10,0,1,1,1},
                {2,1,overshoot ? 10.L : 1.L,0,overshoot ? 10.L : 1.L,1,1},
                {2,3,1,0,overshoot ? 1.L : 0.5L,overshoot ? 0.L : 1.L,1},
                {3,1,1,0,overshoot ? 1.L : 0.5L,overshoot ? 0.L : 1.L,1},
                {2,4,1,0,overshoot ? 3.L : 2.L,0,1},
                {4,1,1,0,overshoot ? 3.L : 2.L,0,1}};
  ta::Network network(data);
  auto& net = ta::detail::Access::Get(network);
  auto& od = net.mutable_od_pairs().at(0);
  od.AddNewRoute({0,1});
  od.AddNewRoute({0,2,3});
  if (initial.size() == 3) od.AddNewRoute({0,4,5});
  od.SetRoutesFlow(initial);

  TrafficAssignment::RouteBasedNewtonStepShiftMethod<T> step(net);
  const T before = net.ObjectiveFunction();
  const T change = step.FlowShift(0, true);
  const auto& result = od.GetRoutesFlow();
  Require(result.size() == expected.size(), "zero route removal");
  for (std::size_t i = 0; i < result.size(); ++i)
    Require(std::abs(result[i] - expected[i]) < 1e-15L && result[i] > 0, "normalized route flow");
  Require(std::abs(std::accumulate(result.begin(), result.end(), T(0)) - 10) < 1e-15L,
          "OD flow conservation");
  Require(network.link(0).flow() == 10, "shared prefix");
  Require(std::abs(std::abs(before - net.ObjectiveFunction()) - change) < 1e-14L,
          "priority score differs from the change in total objective");
  if (initial == expected) Require(change == 0, "equal costs should yield a zero step");

  const auto flows = network.flows();
  const T direct = overshoot ? 0 : expected[0];
  const T via_three = expected[overshoot ? 0 : 1];
  const T via_four = initial.size() == 3 ? expected.back() : 0;
  Require(flows == std::vector<T>{10, direct, via_three, via_three, via_four, via_four},
          "wrong branch flows after projection");

  if (overshoot && initial.size() == 2) {
    // Re-add a deleted donor, first as an unused column and then with flow.
    for (T donor : {T(0), T(1)}) {
      Require(od.AddNewRoute({0, 1}), "re-add previously deleted donor");
      if (donor > 0) od.SetRoutesFlow({10 - donor, donor});
      const T objective = net.ObjectiveFunction();
      const T score = step.FlowShift(0, true);
      Require(od.GetRoutesCount() == 1 && network.flows() == flows, "stale donor contribution");
      Require(std::abs(std::abs(objective - net.ObjectiveFunction()) - score) < 1e-14L,
              "objective after re-adding a deleted route");
      Require(step.FlowShift(0, true) == 0, "single-route queue entry");
    }
  }
}

void CheckSharedLinksAcrossODs() {
  // Both OD pairs choose between two congestible links and constant-cost exits.
  ta::NetworkData data;
  data.name = "Shared branches";
  data.number_of_zones = 3;
  data.number_of_nodes = 5;
  data.demand = {{0,10,4}, {0,0,0}, {0,0,0}};
  data.links = {{0,3,1,0,1,1,1}, {0,4,1,0,1,1,1},
                {3,1,1,0,1,0,1}, {4,1,1,0,1,0,1},
                {3,2,1,0,1,0,1}, {4,2,1,0,1,0,1}};
  ta::Network network(data);
  auto& net = ta::detail::Access::Get(network);
  auto& first = net.mutable_od_pairs().at(0);
  auto& second = net.mutable_od_pairs().at(1);
  first.AddNewRoute({0,2});
  first.AddNewRoute({1,3});
  second.AddNewRoute({0,4});
  second.AddNewRoute({1,5});
  first.SetRoutesFlow({8,2});
  second.SetRoutesFlow({1,3});
  TrafficAssignment::RouteBasedNewtonStepShiftMethod<T> step(net);
  Require(step.FlowShift(0, true) == 4, "incorrect priority score on shared branches");
  const std::vector<T> expected{7,7,6,4,1,3};
  Require(network.flows() == expected, "other OD contribution lost");
  second.SetRoutesFlow({3,1});
  Require(step.FlowShift(1, false) == 0, "frozen queue needs no priority score");
  Require(network.flows() == expected, "buffers were not reset between OD pairs");

  try {
    second.SetRoutesFlow({0,-2});
    throw std::runtime_error("accepted an infeasible update");
  } catch (const std::invalid_argument&) {
    Require(network.flows() == expected, "invalid projection modified network flows");
  }
}

int main() {
  CheckStep(false, {4,2,4}, {3,3,4});
  CheckStep(false, {3,3,4}, {3,3,4});
  CheckStep(true, {1,9}, {10});
  CheckStep(true, {1,3,6}, {20.L / 3, 10.L / 3});
  CheckSharedLinksAcrossODs();
}
