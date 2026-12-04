#ifndef PHARE_SIMULATOR_SIMULATOR_SOLVERS_HPP
#define PHARE_SIMULATOR_SIMULATOR_SOLVERS_HPP

#include "initializer/data_provider.hpp"

#include "amr/solvers/solver_ppc.hpp" // IWYU pragma: keep // the hybrid solver is built here
#include "phare_solver.hpp"

#include "simulator/simulator_decl.hpp"
#include "simulator/simulator_def.hpp"
#include "simulator/simulator_mhd_solvers.hpp"

#include <dict.hpp>

#include <memory>

namespace PHARE
{

// SolverPPC's field steps (predictor1_/predictor2_/corrector_) are not defined here,
//  see simulator_solver_steps.hpp

template<auto opts>
void Simulator<opts>::hybrid_solver_init(initializer::PHAREDict const& dict)
{
    if constexpr (has_hybrid_v<opts>)
    {
        using SolverPPC = PHARETypes::Hybrid::Solver_t;
        multiphysInteg_->registerAndInitSolver(
            maxMHDLevel_, maxLevelNumber_ - 1,
            std::make_unique<SolverPPC>(dict["simulation"]["algo"]));
    }
}


template<auto opts>
void Simulator<opts>::mhd_solver_init(initializer::PHAREDict const& dict)
{
    if constexpr (has_mhd_v<opts>)
    {
        // the solver is chosen here among those built, see simulator_mhd_solvers.hpp
        auto const requested = MHDSolverOpts::FROM(dict["simulation"]);
        multiphysInteg_->registerAndInitSolver(
            0, maxMHDLevel_ - 1, make_mhd_solver<opts>(requested, dict["simulation"]["algo"]));
    }
}

} // namespace PHARE

#endif /*PHARE_SIMULATOR_SIMULATOR_SOLVERS_HPP*/
