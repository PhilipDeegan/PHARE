#ifndef PHARE_SIMULATOR_SIMULATOR_MHD_SOLVER_VARIANT_HPP
#define PHARE_SIMULATOR_SIMULATOR_MHD_SOLVER_VARIANT_HPP

// one MHD solver, explicitly instantiated per variant in its own translation unit,
//  see simulator_mhd_solvers.hpp

#include "initializer/data_provider.hpp"

#include "amr/messengers/mhd_messenger.hpp" // IWYU pragma: keep // SolverMHD uses it, see phare_solver.hpp
#include "amr/solvers/mhd_resolver.hpp"
#include "amr/solvers/solver_mhd.hpp"
#include "amr/types/amr_types.hpp"
#include "phare_solver.hpp"

#include "simulator/simulator_def.hpp"
#include "simulator/simulator_mhd_solvers.hpp"

#include <memory>

namespace PHARE
{

template<auto opts, MHDSolverOpts solver_opts>
std::unique_ptr<MHDISolver_t> make_mhd_solver_variant(initializer::PHAREDict const& algo)
{
    static_assert(solver_opts.ghost_width() == opts.mhd_ghost_width,
                  "the solver's reconstruction needs another ghost width than the module's");
    using Model_t   = solver::PHARE_Types<opts>::MHD::Model_t;
    using Stepper_t = solver::MHDResolver<solver_opts, Model_t>::MHDTimeStepper_t;
    using Solver_t  = solver::SolverMHD<Model_t, amr::SAMRAI_Types, Stepper_t>;
    return std::make_unique<Solver_t>(algo);
}

} // namespace PHARE

#endif /*PHARE_SIMULATOR_SIMULATOR_MHD_SOLVER_VARIANT_HPP*/
