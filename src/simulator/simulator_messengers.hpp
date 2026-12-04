#ifndef PHARE_SIMULATOR_SIMULATOR_MESSENGERS_HPP
#define PHARE_SIMULATOR_SIMULATOR_MESSENGERS_HPP

#include "simulator/simulator_decl.hpp"

// the messengers are built here, see phare_solver.hpp
#include "amr/messengers/hybrid_hybrid_messenger_strategy.hpp" // IWYU pragma: keep
#include "amr/messengers/mhd_hybrid_messenger_strategy.hpp"    // IWYU pragma: keep
#include "amr/messengers/mhd_messenger.hpp"                    // IWYU pragma: keep

#include "amr/data/particles/refine/particles_data_split.hpp"
#include "amr/messengers/refinement_config.hpp"
#include "phare_core.hpp"
#include "simulator/simulator_splitter.hpp"

#include <cstddef>
#include <stdexcept>

namespace PHARE
{

template<auto opts>
void Simulator<opts>::messengers_init()
{
    multiphysInteg_->registerAndSetupMessengers(messengerFactory_);
}

// the particle refine operators for the count the input asks for
template<auto opts>
amr::ParticleRefineOps Simulator<opts>::particle_refine_ops(std::size_t const nbRefinedPart)
{
    if constexpr (!opts.hybrid_enabled)
        throw std::runtime_error("no particle refinement without a hybrid model");
    else
        return with_splitter<opts>(nbRefinedPart, []<typename Splitter>() {
            using ParticleArray_t = core::PHARE_Types<opts>::Hybrid::ParticleArray_t;
            return amr::makeParticleRefineOps<ParticleArray_t, Splitter>();
        });
}

} // namespace PHARE

#endif /*PHARE_SIMULATOR_SIMULATOR_MESSENGERS_HPP*/
