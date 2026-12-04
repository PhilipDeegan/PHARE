// one part of the cpp_<PHARE_SIM_ID> module, see simulator/simulator_decl.hpp
// split to bound compiler memory per translation unit

#if !defined(PHARE_SIM_STR) || !defined(PHARE_SIM_ID)
#error // needs PHARE_SIM_STR! like "1, 1, 1"
#endif // PHARE_SIM_STR

// the definitions this unit explicitly instantiates
#include "simulator/simulator_models.hpp" // IWYU pragma: keep

#include "python3/cpp_simulator_opts.hpp" // IWYU pragma: keep

namespace PHARE
{
template void
Simulator<pydata::simulator_options>::hybrid_model_init(initializer::PHAREDict const&);
template void Simulator<pydata::simulator_options>::mhd_model_init(initializer::PHAREDict const&);
template std::string Simulator<pydata::simulator_options>::models_to_str() const;
} // namespace PHARE
