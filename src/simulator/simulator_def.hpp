#ifndef PHARE_SIMULATOR_SIMULATOR_DEF_HPP
#define PHARE_SIMULATOR_SIMULATOR_DEF_HPP

#include "initializer/data_provider.hpp"

#include "core/models/options/mhd_options_def.hpp"
#include "core/numerics/reconstructions/reconstruction_nghosts.hpp"

#include <dict.hpp>

#include <array>
#include <cassert>
#include <cstddef>
#include <string>
#include <vector>

namespace PHARE
{

class ISimulator
{
public:
    virtual double startTime()   = 0;
    virtual double endTime()     = 0;
    virtual double currentTime() = 0;
    virtual double timeStep()    = 0;
    virtual bool finished()      = 0;

    virtual void initialize() = 0;
    virtual double advance()  = 0;

    virtual std::vector<int> const& domainBox() const    = 0;
    virtual std::vector<double> const& cellWidth() const = 0;
    virtual std::size_t interporder() const              = 0;

    virtual std::string to_str() = 0;

    virtual ~ISimulator() {}

    virtual bool dump_diagnostics(double timestamp, double timestep)
    {
        return false; // overriding optional
    }
    virtual bool dump_restarts(double timestamp, double timestep)
    {
        return false; // overriding optional
    }
    virtual void flush_diagnostics() {} // overriding optional
};

// the compile time identity of a simulator: what the data layout depends on
//  everything else (e.g. the MHD solver, MHDSolverOpts, or the refined particle count,
//  refined_particle_counts) is chosen at run time, see Simulator::setup
struct SimOpts
{
    std::size_t dimension    = 1;
    std::size_t interp_order = 1; // 0 is no hybrid

    // MHD field ghost width, 0 is no MHD, see MHDOpts::field_ghost_width
    std::size_t mhd_ghost_width = 0;

    // derived — two independent axes, never one as the other's negation
    bool hybrid_enabled = interp_order > 0;
    bool mhd_enabled    = mhd_ghost_width > 0;

    static SimOpts FROM(initializer::PHAREDict const& dict);
};


// the MHD solver of a simulator: one module can hold several, chosen by the input dict
//  field names match what solver::MHDResolver reads
struct MHDSolverOpts
{
    MHDOpts::ReconstructionType reconstruction_type = MHDOpts::ReconstructionType::MHDOff;
    MHDOpts::SlopeLimiterType slope_limiter_type    = MHDOpts::SlopeLimiterType::MHDOff;
    MHDOpts::RiemannSolverType riemann_solver_type  = MHDOpts::RiemannSolverType::MHDOff;
    bool Hall                                       = false;

    constexpr std::size_t ghost_width() const
    {
        return MHDOpts::field_ghost_width(reconstruction_type);
    }

    static MHDSolverOpts FROM(initializer::PHAREDict const& dict);
};


namespace detail
{
    template<typename Enum>
    Enum enum_from(initializer::PHAREDict const& dict, std::string const& key, Enum const def)
    {
        return static_cast<Enum>(cppdict::get_value(dict, key, static_cast<int>(def)));
    }
} // namespace detail


MHDSolverOpts inline MHDSolverOpts::FROM(initializer::PHAREDict const& dict)
{
    MHDSolverOpts static const defaults{};
    return {
        detail::enum_from(dict, "reconstruction", defaults.reconstruction_type),
        detail::enum_from(dict, "limiter", defaults.slope_limiter_type),
        detail::enum_from(dict, "riemann", defaults.riemann_solver_type),
        cppdict::get_value(dict, "hall", defaults.Hall),
    };
}


SimOpts inline SimOpts::FROM(initializer::PHAREDict const& dict)
{
    SimOpts static const defaults{};

    auto const dimension = static_cast<std::size_t>(
        cppdict::get_value(dict, "dimension", static_cast<int>(defaults.dimension)));
    auto const interp_order = static_cast<std::size_t>(
        cppdict::get_value(dict, "interp_order", static_cast<int>(defaults.interp_order)));

    return {
        dimension,
        interp_order,
        MHDSolverOpts::FROM(dict).ghost_width(),
    };
}


constexpr bool operator==(SimOpts const& lhs, SimOpts const& rhs)
{
    return lhs.dimension == rhs.dimension             //
           and lhs.interp_order == rhs.interp_order   //
           and lhs.mhd_ghost_width == rhs.mhd_ghost_width;
}

constexpr bool operator==(MHDSolverOpts const& lhs, MHDSolverOpts const& rhs)
{
    return lhs.reconstruction_type == rhs.reconstruction_type //
           and lhs.slope_limiter_type == rhs.slope_limiter_type   //
           and lhs.riemann_solver_type == rhs.riemann_solver_type //
           and lhs.Hall == rhs.Hall;
}


// the MHD solvers a simulator for opts can run, specialized where the simulator is built
//  (src/python3/cpp_simulator_opts.hpp), an input asking for any other is an error at setup
template<auto opts>
constexpr auto mhd_solver_variants = std::array<MHDSolverOpts, 0>{};


// the refined particle counts implemented for the dimension and interpolation order of opts, the
//  first is the default: chosen at run time, simulation/refined_particle_nbr, among these, all built
//  see Simulator::particle_refine_ops, mirrored by valid_refined_particle_nbr in pharein
template<auto opts>
constexpr auto refined_particle_counts()
{
    constexpr auto dim = opts.dimension, interp = opts.interp_order;
    static_assert(dim >= 1 and dim <= 3 and interp >= 1 and interp <= 3);

    if constexpr (dim == 1)
    {
        if constexpr (interp == 1)
            return std::array<std::size_t, 2>{2, 3};
        else if constexpr (interp == 2)
            return std::array<std::size_t, 3>{2, 3, 4};
        else
            return std::array<std::size_t, 4>{2, 3, 4, 5};
    }
    else if constexpr (dim == 2)
    {
        if constexpr (interp == 1)
            return std::array<std::size_t, 4>{4, 5, 8, 9};
        else if constexpr (interp == 2)
            return std::array<std::size_t, 5>{4, 5, 8, 9, 16};
        else
            return std::array<std::size_t, 5>{4, 5, 8, 9, 25};
    }
    else // the splitters of split_3d.hpp, pharein lists more
        return std::array<std::size_t, 3>{6, 12, 27};
}


constexpr auto inline phare_exe_default_simulators()
{
    // feel free to change as you wish
    auto constexpr opts = [](std::size_t dim, std::size_t interp) { return SimOpts{dim, interp}; };

    return std::array{
        opts(1, 1), opts(1, 2), opts(1, 3), //
        opts(2, 1), opts(2, 2), opts(2, 3), //
        opts(3, 1), opts(3, 2), opts(3, 3), //
    };
}



} // namespace PHARE

#endif /*PHARE_SIMULATOR_SIMULATOR_DEF_HPP*/
