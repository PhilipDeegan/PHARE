#ifndef PHARE_OPTIONS_HYBRID_OPTIONS_HPP
#define PHARE_OPTIONS_HYBRID_OPTIONS_HPP


#include "core/data/grid/impl/yee/gridlayout_hybrid_yee.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"

#include <array>
#include <cstddef>


namespace PHARE
{

// all a hybrid field layout depends on
//  any type with these members works as the key, a reduced key lets every simulator of the
//  same dimension and interpolation order share the layout types whatever the rest of its options
struct HybridLayoutKey
{
    std::size_t dimension    = 1;
    std::size_t interp_order = 1;
};


template<auto opts>
struct HybridFieldOptions
{
    using Quantity = core::HybridQuantity;
    using Scalar   = Quantity::Scalar;
    using Vector   = Quantity::Vector;
    using Tensor   = Quantity::Tensor;

    auto static constexpr dimension            = opts.dimension;
    auto static constexpr interp_order         = opts.interp_order;
    auto static constexpr field_ghost_width    = std::array{2, 4, 4}[interp_order - 1];
    auto static constexpr particle_ghost_width = std::array{1, 2, 2}[interp_order - 1];
};

template<HybridFieldOptions opts>
struct HybridOptions
{
    using GridLayoutImpl = core::hybrid::GridLayoutImplYee<opts>;
    using FieldOptions   = decltype(opts);

    auto static constexpr field_options        = opts;
    auto static constexpr dimension            = opts.dimension;
    auto static constexpr interp_order         = opts.interp_order;
    auto static constexpr field_ghost_width    = opts.field_ghost_width;
    auto static constexpr particle_ghost_width = opts.particle_ghost_width;
};




} // namespace PHARE

#endif // PHARE_OPTIONS_HYBRID_OPTIONS_HPP
