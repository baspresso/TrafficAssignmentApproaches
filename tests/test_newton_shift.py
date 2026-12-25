"""Route-based Newton assignment on small networks without external inputs."""

import numpy as np
import pytest

import traffic_assignment as ta


def shared_prefix(origins=1):
    # Each origin has a private fork. The two branches have equal cost at
    # equal flow, and all trips must traverse the link into the fork.
    source = np.arange(origins)
    sink = np.full(origins, origins)
    fork = source + origins + 1
    via = fork + origins
    demand = np.zeros((origins + 1, origins + 1))
    demand[:origins, origins] = 10
    return ta.network_from_arrays(
        "Forks", init_node=np.column_stack([source, fork, fork, via]).ravel(),
        term_node=np.column_stack([fork, sink, via, sink]).ravel(),
        capacity=10, free_flow_time=[1, 2, 1, 1] * origins, b=1, power=1, demand=demand,
    )


def test_shared_prefix_after_capacity_change_and_reset():
    network = shared_prefix()
    solver = ta.RouteBasedApproach(network)
    initial = ta.solve_tap(network, solver)
    np.testing.assert_allclose(initial.flows, [10, 5, 5, 5], rtol=0, atol=1e-12)

    # Tripling the direct branch's capacity gives it three quarters of demand.
    network.set_capacities([10, 30, 10, 10])
    for reset in (False, True):
        result = ta.solve_tap(network, solver, reset=reset)
        np.testing.assert_allclose(result.flows, [10, 7.5, 2.5, 2.5], rtol=0, atol=1e-12)
        assert abs(result.relative_gap) < 1e-12


@pytest.mark.parametrize("threads", [1, 4])
def test_route_search_on_independent_forks(threads):
    # 50 active origins and 200 links enable parallel shortest-path search.
    network = shared_prefix(50)
    result = ta.solve_tap(network, "routebased", route_search_threads=threads)
    np.testing.assert_allclose(result.flows, [10, 5, 5, 5] * 50, rtol=0, atol=1e-12)
    assert abs(result.relative_gap) < 1e-12


def test_congested_ring_conserves_flow():
    origins = np.arange(8)
    starts = np.repeat(origins, 2)
    ends = (starts + [1, 3] * 8) % 8
    demand = 3 * (origins[:, None] + 1) * (1 - np.eye(8))
    network = ta.network_from_arrays(
        "Ring", init_node=starts, term_node=ends, capacity=50,
        free_flow_time=1, b=1, power=4, demand=demand,
    )
    result = ta.solve_tap(network, "routebased", relative_gap_tolerance=1e-8, max_iterations=1000)
    assert abs(result.relative_gap) <= 1e-8
    assert np.all(result.flows >= 0)
    outflow = np.bincount(starts, weights=result.flows)
    inflow = np.bincount(ends, weights=result.flows)
    np.testing.assert_allclose(outflow - inflow, demand.sum(axis=1) - demand.sum(axis=0), rtol=0, atol=1e-9)
