#ifndef PHARE_TEST_SIMULATOR_PER_TEST_HPP
#define PHARE_TEST_SIMULATOR_PER_TEST_HPP

#include "initializer/data_provider.hpp"
#include "initializer/python_data_provider.hpp"

#include "core/models/options/mhd_options_def.hpp"

#include "phare_mpi.hpp" // IWYU pragma: keep

#include "amr/wrappers/hierarchy.hpp"
#include "phare_solver.hpp"

#include "simulator/simulator.hpp"
#include "simulator/simulator_def.hpp"

#include <SAMRAI/hier/VariableDatabase.h>

#include <gtest/gtest.h>

#include <cstddef>
#include <memory>
#include <string>

using SimOpts = PHARE::SimOpts;

namespace
{
using PHARE::has_hybrid_v;
using PHARE::has_mhd_v;
static_assert(has_hybrid_v<SimOpts{}> && !has_mhd_v<SimOpts{}>); // hybrid

// MHD ghost width 4 (dim,interp,mhd_ghost_width), see SimOpts
static_assert(has_hybrid_v<SimOpts{2, 1, 4}> && has_mhd_v<SimOpts{2, 1, 4}>);   // coupled
static_assert(!has_hybrid_v<SimOpts{2, 0, 4}> && has_mhd_v<SimOpts{2, 0, 4}>); // MHD
} // namespace

struct __attribute__((visibility("hidden"))) StaticIntepreter
{
    static inline std::shared_ptr<PHARE::initializer::PythonDataProvider> input{nullptr};

    static StaticIntepreter& INSTANCE()
    {
        static StaticIntepreter i;
        return i;
    }
};


template<std::size_t _dim>
struct HierarchyMaker
{
    HierarchyMaker(PHARE::initializer::PHAREDict& dict)
        : hierarchy{std::make_shared<PHARE::amr::DimHierarchy<_dim>>(dict)}
    {
    }
    std::shared_ptr<PHARE::amr::Hierarchy> hierarchy;
};



// Bool-specialized selectors: naming PHARETypes::Hybrid::Model_t (or ::MHD::Model_t) at class
// scope unconditionally would force instantiation of the disabled model's empty stack — same
// trap solved for Simulator itself via HybridSimState/MHDSimState.
template<auto opts, bool enabled = PHARE::has_hybrid_v<opts>>
struct HybridModelSelector
{
    using type = void;
};
template<auto opts>
struct HybridModelSelector<opts, true>
{
    using type = PHARE::solver::PHARE_Types<opts>::Hybrid::Model_t;
};

template<auto opts, bool enabled = PHARE::has_mhd_v<opts>>
struct MHDModelSelector
{
    using type = void;
};
template<auto opts>
struct MHDModelSelector<opts, true>
{
    using type = PHARE::solver::PHARE_Types<opts>::MHD::Model_t;
};

template<auto opts>
struct SimulatorTestParam : private HierarchyMaker<opts.dimension>, public PHARE::Simulator<opts>
{
    static constexpr std::size_t dim = opts.dimension;

    using Simulator   = PHARE::Simulator<opts>;
    using PHARETypes  = PHARE::solver::PHARE_Types<opts>;
    using Hierarchy   = PHARE::amr::Hierarchy;
    using HybridModel = HybridModelSelector<opts>::type;
    using MHDModel    = MHDModelSelector<opts>::type;
    using HierarchyMaker<dim>::hierarchy;
    using Simulator::integrator_;

    auto& dict(std::string job_py)
    {
        auto& input = StaticIntepreter::INSTANCE().input;
        if (!input)
        {
            input = std::make_shared<PHARE::initializer::PythonDataProvider>(job_py);
            input->read();
        }
        SAMRAI::hier::VariableDatabase::getDatabase();
        return PHARE::initializer::PHAREDictHandler::INSTANCE().dict();
    }

    SimulatorTestParam(std::string job_py = "job")
        : HierarchyMaker<dim>{dict(job_py)}
        , Simulator{this->hierarchy}
    {
        Simulator::setup(dict(job_py));
        Simulator::initialize();
    }

    void reset_dman() { Simulator::reset_dman(); }
};


template<typename SimulatorParam>
struct SimulatorTest : public ::testing::Test
{
};

using Simulators = testing::Types<SimulatorTestParam<SimOpts{1, 1}>>;
TYPED_TEST_SUITE(SimulatorTest, Simulators);


// one simulator per dim/interp: the refined particle count is chosen at run time, from the input
//  one binary per dim/interp, see tests/diagnostic/CMakeLists.txt
template<std::size_t dim, std::size_t interp>
struct SimulatorPermutations
{
    using type = testing::Types<SimulatorTestParam<SimOpts{dim, interp}>>;
};


#endif /* PHARE_TEST_SIMULATOR_PER_TEST_H */
