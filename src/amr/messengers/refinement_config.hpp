#ifndef PHARE_REFINEMENT_CONFIG_HPP
#define PHARE_REFINEMENT_CONFIG_HPP

#include "initializer/data_provider.hpp"

#include "amr/data/field/refine/field_refiner_kernel.hpp"

#include <dict.hpp>

#include <cstddef>
#include <functional>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>

namespace SAMRAI::hier
{
class RefineOperator;
} // namespace SAMRAI::hier

namespace PHARE::amr
{

/**
 * @brief Runtime selection of the field-refinement order.
 *
 * The refine-op members of the messengers are built from the runtime kernels
 * (makeRefineKernel / makeMagneticRefineKernel), whose stencil is selected by this order.
 * FieldRefinementOrder::Linear (order 2) is the only supported value for now; this struct is the
 * extension point for higher orders.
 *
 * The particle refine operators are chosen at run time too: the refined particle count is read
 * from the dict, and the simulator, which knows what its module was built with, gives the
 * function making the operators for it (Simulator::particle_refine_ops), so the messengers
 * are not templated on the count.
 */
struct ParticleRefineOps
{
    std::shared_ptr<SAMRAI::hier::RefineOperator> interior, levelGhostOld, levelGhostNew;
};

struct RefinementConfig
{
    FieldRefinementOrder order = FieldRefinementOrder::Linear;

    //! none is the default for the simulator's dimension and interpolation order
    std::optional<std::size_t> nbRefinedPart;

    //! one set per messenger, for the hybrid ones
    std::function<ParticleRefineOps()> makeParticleRefineOps;

    //! Read the optional field-refinement selection from the dict. Absent "AMR"/"refinement"/
    //! "order" nodes at any level of the path ⇒ the RefinementConfig default order. Only order 2
    //! (Linear) is supported; this is the one place a raw dict value is validated against it.
    RefinementConfig static FROM(PHARE::initializer::PHAREDict const& dict)
    {
        PHARE::amr::RefinementConfig config;
        auto const rawOrder = cppdict::get_value(dict, "simulation/AMR/refinement/order", int{2});
        if (rawOrder != 2)
            throw std::runtime_error("unsupported field refinement order: "
                                     + std::to_string(rawOrder) + " (only 2 is supported)");
        config.order = static_cast<FieldRefinementOrder>(rawOrder);
        if (auto const nbr = cppdict::get_value(dict, "simulation/refined_particle_nbr", int{-1});
            nbr >= 0)
            config.nbRefinedPart = static_cast<std::size_t>(nbr);
        return config;
    }
};

} // namespace PHARE::amr

#endif
