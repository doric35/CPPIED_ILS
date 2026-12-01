#include "../test_fixture.hpp"
#include "../../include/neighborhoods/neighborhood.hpp"
#include "../../include/engines/tsp_engine.hpp"
#include "../../include/neighborhoods/neighborhood_trim.hpp"
#include "../../include/neighborhoods/neighborhood_cut.hpp"
// neighborhood_tsp::trial is private; expose it (same trick as test_tsp.cpp).
#define private protected
#include "../../include/neighborhoods/neighborhood_tsp.hpp"
#undef private
#include "../../include/construction/dp_sweeper.hpp"

// ============================================================================
// Why DpSweeper::solveTspReduction can increase the cost of its input
// (dp_sweeper_fixture.TspReductionDoesNotIncreaseCost fails for ~13% of the
// seeds).
//
// solveTspReduction() = setInitialSolutionAlternateOrientations()
//                       + neighborhood_tsp::local_search().
//
//  (1) Defect (fixed): the input path was re-oriented (every odd segment
//      flipped) before the local search, and the original path was not kept.
//      The local search only guarantees "not worse than the re-oriented path".
//      On the fixture path, re-orienting goes from {39,13} to {67,21}, so any
//      TSP tour in [{39,13}, {67,21}) was accepted although worse than the
//      input. solveTspReduction now keeps the input when it is better.
//
//  (2) Not a defect, a quality limitation: the TSP distance matrix stores
//      cost_t::length only; turns are dropped. Tours with the same length but
//      more turns are ties for LKH. With seed 0 the split instance admits a
//      tour costing {39,13} and LKH returns one costing {39,14}: both have the
//      same TSP objective (18). neighborhood_tsp's lexicographic guard
//      (trial.cost < solution.cost) means its input is never degraded, so this
//      only made (1) visible. The two tests documenting it are DISABLED_: they
//      describe a possible improvement (turn-aware weights), not a bug.
// ============================================================================

namespace {

struct tsp_reduction_sweeper : public DpSweeper {
    using DpSweeper::DpSweeper;
    using DpSweeper::geometry;
    using DpSweeper::coverage;
    using DpSweeper::setInitialSolutionAlternateOrientations;
    using DpSweeper::solveTspReduction;
};

struct tsp_reduction_neighborhood : public neighborhood_tsp {
    tsp_reduction_neighborhood(cppied_context& c, cppied_instance& i, cppied_solution& s)
        : neighborhood_tsp(c, i, s) { trial = s; }
    using neighborhood::geometry;
    using neighborhood::coverage;
    using neighborhood_tsp::trial;
    using neighborhood_tsp::buildTspInstance;
    using neighborhood_tsp::setTrialFromTspTour;
};

// Seed with which the split path and the LKH tour of the defect (2) tests
// were recorded (macOS, libc++). The random draws behind a seed differ between
// standard libraries, so no test may rely on what LKH returns for it.
constexpr unsigned FAILING_SEED = 0;

// Seeds swept by the seed-independent tests.
constexpr unsigned N_SEEDS = 20;

// 1-based TSP tour that visits trial.path[k] in the listed order, forward
// (false) or flipped (true). Ids 1..3 are the dummy nodes; segment k uses
// ids 3k+4 .. 3k+6 (see neighborhood_tsp::tour_id_to_segment).
std::vector<int> tourOf(const std::vector<std::pair<int, bool>>& order) {
    std::vector<int> t = {1, 2, 3};
    for (auto [k, flipped] : order) {
        if (!flipped) { t.push_back(3*k + 4); t.push_back(3*k + 5); t.push_back(3*k + 6); }
        else          { t.push_back(3*k + 6); t.push_back(3*k + 5); t.push_back(3*k + 4); }
    }
    return t;
}

int tourLength(const Eigen::MatrixXi& D, const std::vector<int>& t) {
    int length = 0;
    for (std::size_t k = 0; k < t.size(); ++k)
        length += D(t[k] - 1, t[(k + 1) % t.size()] - 1);
    return length;
}

} // namespace

class tsp_reduction_fixture : public cppied_context_fixture {
protected:
    cppied_solution sol;

    // Same path as dp_sweeper_fixture.
    static std::vector<segment> inputPath() {
        return {{6, 11}, {23, 18}, {44, 42}, {48, 51}, {30, 35}, {75, 73}, {62, 63}};
    }

    void SetUp() override {
        cppied_context_fixture::SetUp();
        sol.path = inputPath();
        sol.coverage = Eigen::VectorXd::Zero(P.req.size());
        coverage_engine(P).reset(sol);
        sol.cost = path_engine(P).cost(sol);
        ctx.start_time = std::chrono::high_resolution_clock::now();
    }
};

// ---------------------------------------------------------------------------
// Deterministic reproduction of the flaky dp_sweeper test.
// ---------------------------------------------------------------------------

// Regression (defect 1): same check as dp_sweeper_fixture.TspReductionDoesNotIncreaseCost,
// for every seed of a sweep: no seed may give a path worse than the input.
TEST_F(tsp_reduction_fixture, SolveTspReductionDoesNotIncreaseInputCost_AnySeed) {
    const cost_t before = sol.cost;
    ASSERT_EQ(before, (cost_t{39, 13}));
    for (unsigned seed = 0; seed < N_SEEDS; ++seed) {
        cppied_solution s = sol;
        tsp_reduction_sweeper dps(ctx, P, s);
        ctx.rng.seed(seed);
        dps.solveTspReduction();
        EXPECT_LE(s.cost, before) << "seed " << seed << ": TSP reduction returned a path worse than its input";
    }
}

// ---------------------------------------------------------------------------
// Defect (1): the re-orientation is not undone.
// ---------------------------------------------------------------------------

// Fact used by the other tests (green): re-orienting the fixture path is a
// large degradation, which opens the acceptance window of the local search.
TEST_F(tsp_reduction_fixture, AlternateOrientationsDegradeFixturePath) {
    tsp_reduction_sweeper dps(ctx, P, sol);
    const cost_t before = sol.cost;
    dps.setInitialSolutionAlternateOrientations();
    EXPECT_GT(dps.geometry.cost(sol), before);
}

// Control (green): neighborhood_tsp never worsens the path it receives. The
// increase is therefore relative to the path before re-orientation.
TEST_F(tsp_reduction_fixture, TspLocalSearchDoesNotWorsenItsOwnInput_AnySeed) {
    for (unsigned seed = 0; seed < N_SEEDS; ++seed) {
        cppied_solution s = sol;
        tsp_reduction_sweeper dps(ctx, P, s);
        dps.setInitialSolutionAlternateOrientations();
        s.cost = dps.geometry.cost(s);
        const cost_t reoriented = s.cost;
        ctx.rng.seed(seed);
        neighborhood_tsp(ctx, P, s).local_search();
        EXPECT_LE(s.cost, reoriented) << "seed " << seed;
    }
}

// Regression (defect 1): solveTspReduction must keep the better of its input
// and the TSP result. A worse TSP result is forced without relying on LKH:
// with an LKH executable that does not exist, tsp_engine::lkh returns the
// warm start, i.e. the split re-oriented path in its order. Splitting a
// straight segment does not change the cost, so the local search keeps the
// re-oriented path ({67,21}), worse than the input ({39,13}) for every seed
// and every platform.
class tsp_reduction_no_lkh_fixture : public tsp_reduction_fixture {
protected:
    void SetUp() override {
        tsp_reduction_fixture::SetUp();
        ctx.config["LKH_EXECUTABLE"] = ctx.config.at("WORKING_DIRECTORY") + "/" + ctx.run_id + "_no_lkh";
        ASSERT_FALSE(std::filesystem::exists(ctx.config.at("LKH_EXECUTABLE")));
    }
};

// Precondition (green): without LKH, the local search returns nothing better
// than the re-oriented path, which is worse than the input.
TEST_F(tsp_reduction_no_lkh_fixture, LocalSearchKeepsReorientedPathWithoutLkh_AnySeed) {
    for (unsigned seed = 0; seed < N_SEEDS; ++seed) {
        cppied_solution reoriented = sol;
        tsp_reduction_sweeper tmp(ctx, P, reoriented);
        tmp.setInitialSolutionAlternateOrientations();
        reoriented.cost = tmp.geometry.cost(reoriented);
        const cost_t before_search = reoriented.cost;
        ctx.rng.seed(seed);
        EXPECT_FALSE(neighborhood_tsp(ctx, P, reoriented).local_search()) << "seed " << seed;
        EXPECT_EQ(reoriented.cost, before_search) << "seed " << seed;
        EXPECT_GT(reoriented.cost, sol.cost) << "seed " << seed;
    }
}

TEST_F(tsp_reduction_no_lkh_fixture, SolveTspReductionKeepsInputWhenTspResultIsWorse_AnySeed) {
    const cost_t input = sol.cost;
    for (unsigned seed = 0; seed < N_SEEDS; ++seed) {
        cppied_solution s = sol;
        tsp_reduction_sweeper dps(ctx, P, s);
        ctx.rng.seed(seed);
        dps.solveTspReduction();
        EXPECT_EQ(s.cost, input) << "seed " << seed << ": input " << input << " discarded for " << s.cost;
        EXPECT_EQ(s.path, inputPath()) << "seed " << seed;
    }
}

// ---------------------------------------------------------------------------
// Defect (2): the TSP objective ignores turns. No LKH call: the split path is
// the one drawn with FAILING_SEED, and both tours are written by hand.
// ---------------------------------------------------------------------------

class tsp_objective_fixture : public tsp_reduction_fixture {
protected:
    // Re-oriented fixture path after splitTrial() with FAILING_SEED.
    static std::vector<segment> splitPath() {
        return {{6, 10}, {11, -1}, {18, -1}, {19, 23}, {44, 42},
                {51, 48}, {30, 35}, {73, 75}, {62, 63}};
    }
    // Same visiting order and orientations as the input path.
    static std::vector<int> inputTour() {
        return tourOf({{0, false}, {1, false}, {3, true}, {2, true}, {4, false},
                       {5, true}, {6, false}, {7, true}, {8, false}});
    }
    // Tour returned by LKH with FAILING_SEED.
    static std::vector<int> lkhTour() {
        return tourOf({{0, false}, {8, false}, {5, false}, {4, true}, {2, false},
                       {3, false}, {1, true}, {7, false}, {6, true}});
    }

    void SetUp() override {
        tsp_reduction_fixture::SetUp();
        sol.path = splitPath();
        sol.coverage = Eigen::VectorXd::Zero(P.req.size());
        coverage_engine(P).reset(sol);
        sol.cost = path_engine(P).cost(sol);
    }

    cost_t pathCost(tsp_reduction_neighborhood& n, std::vector<int> tour) {
        n.trial = sol;
        n.setTrialFromTspTour(tour);
        return n.geometry.cost(n.trial);
    }
};

// Sanity (green): the hand-written tours decode to the expected paths.
TEST_F(tsp_objective_fixture, HandWrittenToursDecodeToExpectedCosts) {
    tsp_reduction_neighborhood n(ctx, P, sol);
    EXPECT_EQ(pathCost(n, inputTour()), (cost_t{39, 13}));
    EXPECT_EQ(pathCost(n, lkhTour()), (cost_t{39, 14}));
}

// Possible improvement (disabled, fails by design): two tours with different
// path costs have the same TSP objective, so LKH cannot prefer the one with
// fewer turns. Enable if the distance matrix becomes turn-aware.
TEST_F(tsp_objective_fixture, DISABLED_TspObjectiveDistinguishesToursThatDifferInTurns) {
    tsp_reduction_neighborhood n(ctx, P, sol);
    const Eigen::MatrixXi D = n.buildTspInstance().distances;
    const cost_t inputCost = pathCost(n, inputTour());
    const cost_t lkhCost = pathCost(n, lkhTour());
    ASSERT_LT(inputCost, lkhCost);
    EXPECT_LT(tourLength(D, inputTour()), tourLength(D, lkhTour()))
        << "TSP objective " << tourLength(D, inputTour()) << " for " << inputCost
        << " vs " << tourLength(D, lkhTour()) << " for " << lkhCost
        << ": the distance matrix keeps cost_t::length only";
}

// Possible improvement (disabled, fails by design; enable if the distance
// matrix becomes turn-aware): an edge weight is a function of the transition
// length only. Edges
// whose transitions have the same length but different turns get the same
// weight, so the matrix cannot rank them. Edges are enumerated as in
// neighborhood_tsp::connectSegmentPair: end of `first` (forward: tsp index
// 3(first+1)+2, flipped: 3(first+1)) to the start of `second` (forward:
// 3(second+1), flipped: 3(second+1)+2).
TEST_F(tsp_objective_fixture, DISABLED_DistanceMatrixEncodesTurns) {
    tsp_reduction_neighborhood n(ctx, P, sol);
    const Eigen::MatrixXi D = n.buildTspInstance().distances;
    struct edge { int weight; cost_t cost; std::string name; };
    std::vector<edge> edges;
    const int size = static_cast<int>(sol.path.size());
    for (int first = 0; first < size; ++first)
        for (int second = first + 1; second < size; ++second)
            for (bool ff : {false, true})
                for (bool sf : {false, true}) {
                    if (first == 0 && ff) continue;   // the root segment is never flipped
                    segment a = ff ? n.geometry.flip_segment(sol.path[first]) : sol.path[first];
                    segment b = sf ? n.geometry.flip_segment(sol.path[second]) : sol.path[second];
                    int row = 3 * (first + 1) + (ff ? 0 : 2);
                    int col = 3 * (second + 1) + (sf ? 2 : 0);
                    std::ostringstream name;
                    name << "{" << a.source << "," << a.target << "}->{" << b.source << "," << b.target << "}";
                    edges.push_back({D(row, col), n.geometry.dist(a, b), name.str()});
                }
    int ties = 0;
    std::string example;
    for (std::size_t i = 0; i < edges.size(); ++i)
        for (std::size_t j = i + 1; j < edges.size(); ++j)
            if (edges[i].weight == edges[j].weight && edges[i].cost != edges[j].cost) {
                if (ties++ == 0) {
                    std::ostringstream os;
                    os << edges[i].name << " " << edges[i].cost << " and " << edges[j].name << " "
                       << edges[j].cost << " both weigh " << edges[i].weight;
                    example = os.str();
                }
            }
    EXPECT_EQ(ties, 0) << ties << " pairs of edges with different costs share a weight, e.g. " << example;
}
