#ifndef PHARE_SIMULATOR_SIMULATOR_SPLITTER_HPP
#define PHARE_SIMULATOR_SIMULATOR_SPLITTER_HPP

#include "core/utilities/constants.hpp"
#include "core/utilities/meta/for_N.hpp"

#include "amr/data/particles/refine/splitter.hpp"

#include "simulator/simulator_def.hpp"

#include <cstddef>
#include <stdexcept>
#include <string>

namespace PHARE
{

template<auto opts, std::size_t nbRefinedPart>
using Splitter_t
    = amr::Splitter<core::DimConst<opts.dimension>, core::InterpConst<opts.interp_order>,
                    core::RefinedParticlesConst<nbRefinedPart>>;

// fn.template operator()<Splitter>() for the refined particle count the input asks for, among those
//  implemented for opts, see refined_particle_counts: the count is chosen at run time
template<auto opts, typename Fn>
auto with_splitter(std::size_t const count, Fn&& fn)
{
    constexpr auto counts = refined_particle_counts<opts>();

    using Result_t = decltype(fn.template operator()<Splitter_t<opts, counts[0]>>());
    Result_t result{};
    bool found = false;
    core::for_N<counts.size()>([&](auto ic) {
        constexpr auto N = counts[ic()];
        if (!found and count == N)
        {
            result = fn.template operator()<Splitter_t<opts, N>>();
            found  = true;
        }
    });

    if (!found)
    {
        std::string built;
        for (auto const c : counts)
            built += (built.empty() ? "" : ", ") + std::to_string(c);
        throw std::runtime_error("refined particle count " + std::to_string(count)
                                 + " is not implemented for dimension " + std::to_string(opts.dimension)
                                 + " and interpolation order " + std::to_string(opts.interp_order)
                                 + ", implemented: " + built);
    }
    return result;
}

} // namespace PHARE

#endif /*PHARE_SIMULATOR_SIMULATOR_SPLITTER_HPP*/
