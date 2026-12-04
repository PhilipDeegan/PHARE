#ifndef PHARE_OPTIONS_MHD_OPTIONS_HPP
#define PHARE_OPTIONS_MHD_OPTIONS_HPP

#include "core/data/grid/impl/yee/gridlayout_mhd_yee.hpp"
#include "core/models/quantities/mhd_quantities.hpp"

#include <cstddef>
#include <cstdint>


namespace PHARE
{

// all an MHD field layout depends on, see SimOpts::mhd_ghost_width
//  any type with these members works as the key, a reduced key lets every simulator of the
//  same dimension and ghost width share the layout types whatever the rest of its options
struct MHDLayoutKey
{
    std::size_t dimension       = 1;
    std::size_t mhd_ghost_width = 0;
};


template<auto opts_>
struct MHDFieldOptions
{
    using Quantity = core::MHDQuantity;
    using Scalar   = Quantity::Scalar;
    using Vector   = Quantity::Vector;
    using Tensor   = Quantity::Tensor;

    auto static constexpr opts      = opts_;
    auto static constexpr dimension = opts.dimension;

    auto static constexpr field_ghost_width = static_cast<std::uint32_t>(opts.mhd_ghost_width);
    static_assert(field_ghost_width > 0, "MHD fields need a ghost width, see SimOpts");
};


template<MHDFieldOptions opts>
struct MHDOptions
{
    using GridLayoutImpl = core::mhd::GridLayoutImplYee<opts>;
    using FieldOptions   = decltype(opts);

    auto static constexpr field_options     = opts;
    auto static constexpr dimension         = opts.dimension;
    auto static constexpr field_ghost_width = opts.field_ghost_width;
};


} // namespace PHARE

#endif // PHARE_OPTIONS_MHD_OPTIONS_HPP
