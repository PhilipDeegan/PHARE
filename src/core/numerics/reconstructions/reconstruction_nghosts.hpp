#ifndef PHARE_RECONSTRUCTION_NGHOSTS_HPP
#define PHARE_RECONSTRUCTION_NGHOSTS_HPP

#include "core/models/options/mhd_options_def.hpp"

#include <cstdint>

namespace PHARE::MHDOpts
{

// Compile-time mapping from ReconstructionType enum to stencil width (nghosts).
// These values correspond to the nghosts member in each reconstruction class.
template<ReconstructionType R>
struct ReconstructionNghosts;

template<>
struct ReconstructionNghosts<ReconstructionType::Constant>
{
    static constexpr std::uint32_t value = 1;
};

template<>
struct ReconstructionNghosts<ReconstructionType::Linear>
{
    static constexpr std::uint32_t value = 2;
};

template<>
struct ReconstructionNghosts<ReconstructionType::WENO3>
{
    static constexpr std::uint32_t value = 2;
};

template<>
struct ReconstructionNghosts<ReconstructionType::WENOZ>
{
    static constexpr std::uint32_t value = 3;
};

template<>
struct ReconstructionNghosts<ReconstructionType::MP5>
{
    static constexpr std::uint32_t value = 3;
};

template<ReconstructionType R>
inline constexpr std::uint32_t reconstruction_nghosts_v = ReconstructionNghosts<R>::value;


// the MHD field ghost width a reconstruction needs, the only part of the reconstruction choice
//  the field layout depends on, see core::nbrGhostsFromReconstruction. 0 if MHD is off
constexpr std::uint32_t field_ghost_width(ReconstructionType const r)
{
    auto const even = [](std::uint32_t const n) { return n % 2 ? n + 1 : n; };
    switch (r)
    {
        case ReconstructionType::Constant: return even(reconstruction_nghosts_v<ReconstructionType::Constant> + 1);
        case ReconstructionType::Linear: return even(reconstruction_nghosts_v<ReconstructionType::Linear> + 1);
        case ReconstructionType::WENO3: return even(reconstruction_nghosts_v<ReconstructionType::WENO3> + 1);
        case ReconstructionType::WENOZ: return even(reconstruction_nghosts_v<ReconstructionType::WENOZ> + 1);
        case ReconstructionType::MP5: return even(reconstruction_nghosts_v<ReconstructionType::MP5> + 1);
        default: return 0;
    }
}

} // namespace PHARE::MHDOpts

#endif // PHARE_RECONSTRUCTION_NGHOSTS_HPP
