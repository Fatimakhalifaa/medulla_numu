/**
 * @file muon_momentum_proxy.h
 * @brief Proxy muon momentum built from the proxy muon energy in
 * muon_energy_proxy.h.
 * @details muon_energy_synth is a TOTAL energy in GeV (it smears
 * leptonic_visible_energy, which sums pvars::energy = KE + mass, /1000).
 * So the proxy momentum is
 *     p_synth = sqrt(E_synth^2 - m_mu^2)      [GeV/c]
 * with m_mu = MUON_MASS / 1000 (MUON_MASS is in MeV in variables.h).
 * If the smearing pushes E_synth below m_mu (only possible for very low
 * energies, below the 0.3 GeV table edge) the momentum is set to 0.
 * Like the energy proxy, these use truth: RegistrationScope::True only, so in a
 * reco tree use type = "true" (value of the matched true interaction).
 *
 * Include AFTER muon_energy_proxy.h.
 */
#ifndef MUON_MOMENTUM_PROXY_H
#define MUON_MOMENTUM_PROXY_H
#include <cmath>
#include <limits>
#include <algorithm>

#include "framework.h"
#include "variables.h"
#include "muon_energy_proxy.h"

namespace vars
{
    /** @brief p = sqrt(E^2 - m^2) in GeV/c; 0 if E <= m; NaN propagates. */
    inline double momentum_from_energy_gev(double e)
    {
        if(!std::isfinite(e)) return std::numeric_limits<double>::quiet_NaN();
        const double m = MUON_MASS / 1000.0;
        return (e > m) ? std::sqrt(e*e - m*m) : 0.0;
    }

    /**
     * @brief Proxy muon momentum [GeV/c] of a TRUE interaction, from
     * muon_energy_synth (smeared with the exiting-muon MCS table).
     */
    template<class T>
    double muon_momentum_synth(const T & obj)
    {
        return momentum_from_energy_gev(muon_energy_synth(obj));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::True, muon_momentum_synth, muon_momentum_synth);

    /**
     * @brief Unsmeared counterpart [GeV/c], from the same true leptonic energy
     * the proxy starts from. Use it to check bias/resolution of the proxy:
     * (muon_momentum_synth - muon_momentum_unsmeared) / muon_momentum_unsmeared.
     */
    template<class T>
    double muon_momentum_unsmeared(const T & obj)
    {
        return momentum_from_energy_gev(leptonic_visible_energy(obj));
    }
    REGISTER_VAR_SCOPE(RegistrationScope::True, muon_momentum_unsmeared, muon_momentum_unsmeared);

    /** @brief Proxy muon kinetic energy [GeV] = E_synth - m_mu (>= 0). */
    template<class T>
    double muon_ke_synth(const T & obj)
    {
        const double e = muon_energy_synth(obj);
        if(!std::isfinite(e)) return std::numeric_limits<double>::quiet_NaN();
        return std::max(0.0, e - MUON_MASS / 1000.0);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::True, muon_ke_synth, muon_ke_synth);
}
#endif // MUON_MOMENTUM_PROXY_H
