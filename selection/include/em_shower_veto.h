/**
 * @file em_shower_veto.h (numu copy: no single_shower_* wrappers)
 * @brief Extra-EM-shower veto, written to be applied identically to the
 * nue CC and numu CC inclusive selections.
 * @details Counts EM showers (pid <= 1: photon or electron) above a kinetic
 * energy threshold, primary AND non-primary, excluding the leading electron
 * when one exists. In the nue sample this is "everything except the signal
 * electron"; in the numu sample there is normally no leading electron, so it
 * is "every EM shower". Requiring zero extra showers therefore means the same
 * thing in both channels and removes pi0 / EM-activity events that the
 * existing no_photons cut misses:
 *   - pi0 photons that SPINE classifies as non-primary (displaced conversion),
 *   - events with two or more primary electron candidates (has_particle_
 *     multiplicity [1,1] is ">= 1", so these currently pass),
 *   - primary photons below the no_photons threshold are NOT counted unless
 *     you lower ke_threshold here.
 * Keep the KE threshold >= ~50 MeV in numu if you do not want Michel
 * electrons (endpoint 52.8 MeV) to count.
 *
 * Include after cuts.h / variables.h / particle_variables.h (same place as
 * cosmic_rejection.h).
 */
#ifndef EM_SHOWER_VETO_H
#define EM_SHOWER_VETO_H
#include <vector>
#include <cmath>
#include <algorithm>

#include "framework.h"
#include "selectors.h"
#include "variables.h"
#include "particle_variables.h"

namespace vars
{
    /**
     * @brief Number of EM showers (pid <= 1) above threshold, excluding the
     * leading electron.
     * @param params params[0] = KE threshold in MeV (default 25).
     */
    template<class T>
    double n_extra_em_showers(const T & obj, std::vector<double> params={25.0,})
    {
        double ke_threshold = params.empty() ? 25.0 : params[0];
        size_t ie = selectors::leading_electron(obj);

        size_t count(0);
        for(size_t i = 0; i < obj.particles.size(); ++i)
        {
            if(i == ie) continue;                      // skip the signal electron
            const auto & p = obj.particles[i];
            if(pvars::pid(p) <= 1 && pvars::ke(p) >= ke_threshold)
                ++count;
        }
        return count;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, n_extra_em_showers, n_extra_em_showers);

    /**
     * @brief Total KE (MeV) in EM showers other than the leading electron.
     * Useful to look at before picking a count threshold.
     */
    template<class T>
    double extra_em_energy(const T & obj, std::vector<double> params={25.0,})
    {
        double ke_threshold = params.empty() ? 25.0 : params[0];
        size_t ie = selectors::leading_electron(obj);

        double sum(0);
        for(size_t i = 0; i < obj.particles.size(); ++i)
        {
            if(i == ie) continue;
            const auto & p = obj.particles[i];
            if(pvars::pid(p) <= 1 && pvars::ke(p) >= ke_threshold)
                sum += pvars::ke(p);
        }
        return sum;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, extra_em_energy, extra_em_energy);
    // Fixed-threshold wrappers: Medulla ignores "title", so each working point
    // needs its own registered name to get its own output branch.
    template<class T> double n_extra_em_25(const T & obj) { return n_extra_em_showers(obj, {25.0}); }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, n_extra_em_25, n_extra_em_25);
    template<class T> double n_extra_em_50(const T & obj) { return n_extra_em_showers(obj, {50.0}); }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, n_extra_em_50, n_extra_em_50);
    template<class T> double n_extra_em_0(const T & obj) { return n_extra_em_showers(obj, {0.0}); }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, n_extra_em_0, n_extra_em_0);
    template<class T> double extra_em_energy_25(const T & obj) { return extra_em_energy(obj, {25.0}); }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, extra_em_energy_25, extra_em_energy_25);

    // -----------------------------------------------------------------------
    // Underlying quantities for studying the veto (not just pass/fail flags).
    // -----------------------------------------------------------------------

    /// Extra EM showers (not the leading electron) split by primary flag, KE >= 25 MeV.
    template<class T>
    double n_extra_primary_em_25(const T & obj)
    {
        size_t ie = selectors::leading_electron(obj);
        size_t n(0);
        for(size_t i = 0; i < obj.particles.size(); ++i)
        {
            const auto & p = obj.particles[i];
            if(i != ie && pvars::pid(p) <= 1 && pvars::primary_classification(p) && pvars::ke(p) >= 25.0) ++n;
        }
        return n;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, n_extra_primary_em_25, n_extra_primary_em_25);

    template<class T>
    double n_extra_nonprimary_em_25(const T & obj)
    {
        size_t ie = selectors::leading_electron(obj);
        size_t n(0);
        for(size_t i = 0; i < obj.particles.size(); ++i)
        {
            const auto & p = obj.particles[i];
            if(i != ie && pvars::pid(p) <= 1 && !pvars::primary_classification(p) && pvars::ke(p) >= 25.0) ++n;
        }
        return n;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, n_extra_nonprimary_em_25, n_extra_nonprimary_em_25);

    /// Index of the highest-KE EM shower other than the leading electron (no threshold).
    template<class T>
    size_t leading_extra_em_index(const T & obj)
    {
        size_t ie = selectors::leading_electron(obj);
        size_t best = kNoMatch;
        double best_ke = -1.0;
        for(size_t i = 0; i < obj.particles.size(); ++i)
        {
            const auto & p = obj.particles[i];
            if(i == ie || pvars::pid(p) > 1) continue;
            double ke = pvars::ke(p);
            if(ke > best_ke) { best_ke = ke; best = i; }
        }
        return best;
    }

    /// KE (MeV) of the highest-KE extra EM shower; PLACEHOLDERVALUE if none.
    template<class T>
    double leading_extra_em_ke(const T & obj)
    {
        size_t i = leading_extra_em_index(obj);
        return i == kNoMatch ? PLACEHOLDERVALUE : pvars::ke(obj.particles[i]);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, leading_extra_em_ke, leading_extra_em_ke);

    /// PID (0 photon, 1 electron) of the highest-KE extra EM shower.
    template<class T>
    double leading_extra_em_pid(const T & obj)
    {
        size_t i = leading_extra_em_index(obj);
        return i == kNoMatch ? PLACEHOLDERVALUE : pvars::pid(obj.particles[i]);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, leading_extra_em_pid, leading_extra_em_pid);

    /// Primary flag (1/0) of the highest-KE extra EM shower.
    template<class T>
    double leading_extra_em_primary(const T & obj)
    {
        size_t i = leading_extra_em_index(obj);
        return i == kNoMatch ? PLACEHOLDERVALUE : pvars::primary_classification(obj.particles[i]);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, leading_extra_em_primary, leading_extra_em_primary);

    /// Distance (cm) from the interaction vertex to the start of the highest-KE extra EM shower.
    /// Large values = displaced conversion (pi0-like photon).
    template<class T>
    double leading_extra_em_vertex_dist(const T & obj)
    {
        size_t i = leading_extra_em_index(obj);
        if(i == kNoMatch) return PLACEHOLDERVALUE;
        const auto & p = obj.particles[i];
        double dx = p.start_point[0] - obj.vertex[0];
        double dy = p.start_point[1] - obj.vertex[1];
        double dz = p.start_point[2] - obj.vertex[2];
        return std::sqrt(dx*dx + dy*dy + dz*dz);
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, leading_extra_em_vertex_dist, leading_extra_em_vertex_dist);

    /// Angle (deg) between the leading electron and the highest-KE extra EM shower.
    /// Small angles = likely a fragment of the electron's own shower.
    template<class T>
    double leading_extra_em_angle_to_e(const T & obj)
    {
        size_t ie = selectors::leading_electron(obj);
        size_t i  = leading_extra_em_index(obj);
        if(ie == kNoMatch || i == kNoMatch) return PLACEHOLDERVALUE;
        const auto & e = obj.particles[ie];
        const auto & p = obj.particles[i];
        double c = e.start_dir[0]*p.start_dir[0] + e.start_dir[1]*p.start_dir[1] + e.start_dir[2]*p.start_dir[2];
        c = std::max(-1.0, std::min(1.0, c));
        return std::acos(c) * 180.0 / M_PI;
    }
    REGISTER_VAR_SCOPE(RegistrationScope::Both, leading_extra_em_angle_to_e, leading_extra_em_angle_to_e);
}

namespace cuts
{
    /**
     * @brief Reject interactions with more than N extra EM showers.
     * @param params params[0] = max extra showers allowed (default 0),
     *               params[1] = KE threshold in MeV (default 25).
     * @return true if n_extra_em_showers <= params[0].
     */
    template<class T>
    bool extra_em_shower_veto(const T & obj, std::vector<double> params={0.0, 25.0})
    {
        if(params.size() != 2)
            throw std::invalid_argument("extra_em_shower_veto requires two parameters: [max_extra_showers, ke_threshold_MeV].");
        // Self-contained (no vars:: call) so it can live in cuts.h, which is
        // included by variables.h and so cannot see vars:: functions.
        size_t ie = selectors::leading_electron(obj);
        size_t count(0);
        for(size_t i = 0; i < obj.particles.size(); ++i)
        {
            if(i == ie) continue;
            const auto & p = obj.particles[i];
            if(pvars::pid(p) <= 1 && pvars::ke(p) >= params[1])
                ++count;
            if(count > params[0])
                return false;
        }
        return true;
    }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, extra_em_shower_veto, extra_em_shower_veto);

    // Fixed working points (see note above about "title").
    template<class T> bool em_veto_0_25(const T & obj) { return extra_em_shower_veto(obj, {0.0, 25.0}); }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, em_veto_0_25, em_veto_0_25);
    template<class T> bool em_veto_0_50(const T & obj) { return extra_em_shower_veto(obj, {0.0, 50.0}); }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, em_veto_0_50, em_veto_0_50);
    template<class T> bool em_veto_1_50(const T & obj) { return extra_em_shower_veto(obj, {1.0, 50.0}); }
    REGISTER_CUT_SCOPE(RegistrationScope::Both, em_veto_1_50, em_veto_1_50);

}
#endif // EM_SHOWER_VETO_H