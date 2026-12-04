#ifndef PHARE_SIMULATOR_SIMULATOR_MHD_SOLVERS_HPP
#define PHARE_SIMULATOR_SIMULATOR_MHD_SOLVERS_HPP

// picks the MHD solver the input asks for among those built for opts (mhd_solver_variants)
//  the solvers themselves are not defined here: each is explicitly instantiated in its own
//  translation unit, see simulator_mhd_solver_variant.hpp, so the solver choice costs one
//  branch at setup and none while advancing

#include "initializer/data_provider.hpp"

#include "core/utilities/meta/for_N.hpp"

#include "amr/solvers/solver.hpp"
#include "amr/types/amr_types.hpp"

#include "simulator/simulator_def.hpp"

#include <array>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>

namespace PHARE
{

using MHDISolver_t = solver::ISolver<amr::SAMRAI_Types>;

// defined in simulator_mhd_solver_variant.hpp
template<auto opts, MHDSolverOpts solver_opts>
std::unique_ptr<MHDISolver_t> make_mhd_solver_variant(initializer::PHAREDict const& algo);


inline std::string to_string(MHDSolverOpts const& v)
{
    constexpr std::array recon{"MHDOff", "Constant", "Linear", "WENO3", "WENOZ", "MP5"};
    constexpr std::array limiter{"MHDOff", "None", "VanLeer", "MinMod"};
    constexpr std::array riemann{"MHDOff", "Rusanov", "HLL", "HLLD"};
    return std::string{recon[static_cast<std::size_t>(v.reconstruction_type)]} + ","
           + limiter[static_cast<std::size_t>(v.slope_limiter_type)] + ","
           + riemann[static_cast<std::size_t>(v.riemann_solver_type)] + ","
           + (v.Hall ? "true" : "false");
}


template<auto opts>
std::unique_ptr<MHDISolver_t> make_mhd_solver(MHDSolverOpts const& requested,
                                              initializer::PHAREDict const& algo)
{
    constexpr auto variants = mhd_solver_variants<opts>;

    std::unique_ptr<MHDISolver_t> solver;
    core::for_N<variants.size()>([&](auto ic) {
        constexpr auto variant = variants[ic()];
        static_assert(variant.ghost_width() == opts.mhd_ghost_width);
        if (!solver and requested == variant)
            solver = make_mhd_solver_variant<opts, variant>(algo);
    });

    if (!solver)
    {
        std::string built;
        for (auto const& variant : variants)
            built += "\n    " + to_string(variant);
        throw std::runtime_error("MHD solver (reconstruction,limiter,riemann,hall) "
                                 + to_string(requested)
                                 + " is not built in this module, built:" + built);
    }
    return solver;
}

} // namespace PHARE

#endif /*PHARE_SIMULATOR_SIMULATOR_MHD_SOLVERS_HPP*/
