#pragma once
// Secant end-time synchronisation for AR::TimeTransformedSymplecticIntegrator::integrateToTime (opt-in).
//
// Compiled only with -D AR_TIME_SYNC_SECANT; without the macro nothing here is used and integrateToTime is the
// original code. With the macro, the runtime switch TimeSyncSecantParameter::enabled (in the manager) is on by
// default.
//
// Approach phase (when the regular ds would reach t_end, ds/g >= t_end - t, g = gt_drift_inv):
//   1. first piece  ds = (t_end - t) g / 2 (accepted; it cannot overshoot; if it does, the secant logic takes over)
//   2. last piece   aimed with the first guess ds = (t_end - t) g, then secant updates on f(ds) = t(ds) - t_end
//                   that keep a bracket from the same step start; bisection if the secant leaves the bracket.
// The regular (energy-controlled) ds caps every approach step. End-time condition (time_error_max), energy-error
// ds control, slow-down and interrupts are unchanged.
//
// Fallbacks (each makes the call run the original end-time logic):
//   A (before the call): kappa = dt x max over member pairs of max(|v|/|r|, sqrt(G m / r^3)) > kappa_max
//   B (after the call):  |dE / E_pot| of the call > energy_error_max: the call-start state is restored and the
//                        call is redone. Only for two-member groups (the case the threshold was calibrated on; in
//                        groups of 3 or more members it fired in about half of the calls without gain). Not applied
//                        when the call had an interrupt.
// For the record only (not used for the decision), the alternative criterion dt x g > ds (regular ds at the call
// start) is counted against kappa > kappa_max.
#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>
#include "Common/Float.h"

namespace AR {

    //! parameters of the secant end-time synchronisation (member of the manager)
    struct TimeSyncSecantParameter {
        bool  enabled;           ///> runtime switch
        Float kappa_max;         ///> fallback A threshold on kappa
        Float energy_error_max;  ///> fallback B threshold on |dE/E_pot| of one call

        TimeSyncSecantParameter(): enabled(true), kappa_max(0.1), energy_error_max(3.9e-15) {}
    };

    //! call counters (member of AR::Profile)
    struct TimeSyncSecantCount {
        typedef long long unsigned int UInt64;
        UInt64 secant;            ///> calls finished with the secant logic
        UInt64 fallback_kappa;    ///> calls run with the original logic by fallback A
        UInt64 fallback_energy;   ///> calls redone with the original logic by fallback B
        UInt64 check_skipped;     ///> secant calls with an interrupt (fallback B not checked)
        UInt64 secant_multi;      ///> secant calls of groups with 3 or more members (fallback B not applied)
        UInt64 alt_only;          ///> record: dt g > ds but kappa <= kappa_max
        UInt64 kappa_only;        ///> record: kappa > kappa_max but dt g <= ds

        TimeSyncSecantCount() { clear(); }
        void clear() { secant = fallback_kappa = fallback_energy = check_skipped = secant_multi = alt_only = kappa_only = 0; }
        void add(const TimeSyncSecantCount& _c) {
            secant += _c.secant; fallback_kappa += _c.fallback_kappa; fallback_energy += _c.fallback_energy;
            check_skipped += _c.check_skipped; secant_multi += _c.secant_multi; alt_only += _c.alt_only; kappa_only += _c.kappa_only;
        }
    };

    //! aiming state of one integrateToTime call
    class TimeSyncSecantState {
        static const int n_piece = 2;    // the approach interval is crossed in n_piece pieces
        static const int n_trial_max = 64;
        bool appr_;          // approach phase
        bool fresh_;         // the current trial starts from a newly accepted state
        bool piece_try_;     // the current trial is a planned piece
        int  piece_done_;    // planned pieces accepted
        int  n_try_;         // overshooting trials from the current start
        Float t_start_;      // start time of the current trial
        Float ds_cap_;       // largest ds allowed in the approach phase (regular / energy-controlled ds)
        Float aim_;          // next aimed ds
        Float last_try_;     // ds of the last trial in the approach phase
        Float range_;        // remaining interval at the start of the approach
        Float s_hi_;         // smallest overshooting ds from the current start
        Float s_[n_trial_max], f_[n_trial_max];  // overshooting trials: ds, t - t_end

        void resetBracket() { n_try_ = 0; s_hi_ = std::numeric_limits<Float>::max(); }

    public:
        TimeSyncSecantState() { reset(); }

        //! forget the approach (call start, or after an interrupt changed the system)
        void reset() {
            appr_ = fresh_ = piece_try_ = false;
            piece_done_ = 0;
            t_start_ = ds_cap_ = aim_ = last_try_ = range_ = 0.0;
            resetBracket();
        }

        //! at the top of the integration loop
        void startTrial(const bool _backup_flag) { fresh_ = _backup_flag; }

        //! before the step: choose ds in the approach phase
        /*! @param[in,out] _ds: the two-switch ds buffer; @param[in] _g: gt_drift_inv (gt_kick_inv without AR_TTL) */
        void chooseDs(Float* _ds, const int _ds_switch, const Float _time, const Float _time_end, const Float _g) {
            t_start_ = _time;
            if (!appr_ && _ds[_ds_switch]/_g >= _time_end - _time) {
                appr_ = true;
                ds_cap_ = _ds[_ds_switch];
                fresh_ = true;
                range_ = _time_end - _time;
                piece_done_ = 0;
            }
            if (!appr_) return;
            if (fresh_) {
                resetBracket();
                piece_try_ = (piece_done_ < n_piece-1);
                if (piece_try_) aim_ = range_*_g/Float(n_piece);  // planned piece, cannot reach t_end
                else aim_ = (_time_end - _time)*_g;             // dt = ds/g
            }
            else if (_ds[_ds_switch]!=last_try_) ds_cap_ = std::min(ds_cap_, _ds[_ds_switch]);  // energy control reduced ds
            const Float ds_try = std::min(aim_, ds_cap_);
            _ds[0] = _ds[1] = ds_try;
            last_try_ = ds_try;
        }

        //! after the energy checks of an accepted step: end-time logic
        /*! \return 0: not in charge (original logic follows); 1: continue the loop; 2: finished (break) */
        template <class Tcount>
        int checkEnd(const Float _time, const Float _time_end, const Float _time_error, const Float _dt, const Float* _ds, const int _ds_switch,
                     bool& _backup_flag, bool& _time_end_flag, Tcount& _step_count_tsyn) {
            if (!(appr_ || _time > _time_end + _time_error)) return 0;
            if (_time < _time_end - _time_error) {   // short: accept, re-aim from the new state
                _step_count_tsyn++;
                if (_dt>0 && piece_try_) piece_done_++;
                if (_dt>0) _backup_flag = true;
                else {
                    ds_cap_ *= 0.5;
                    _backup_flag = false;
                }
                return 1;
            }
            else if (_time > _time_end + _time_error) {   // passed: restore, choose the next ds from the bracket
                _time_end_flag = true;
                _backup_flag = false;
                _step_count_tsyn++;
                piece_try_ = false;
                piece_done_ = n_piece;   // a pass ends the planned pieces
                if (!appr_) {   // pass in the regular phase: the bracket starts from this trial
                    appr_ = true;
                    ds_cap_ = _ds[_ds_switch];
                    last_try_ = _ds[_ds_switch];
                    resetBracket();
                }
                const Float s_n = last_try_, f_n = _time - _time_end, f_0 = t_start_ - _time_end;
                if (n_try_<n_trial_max) { s_[n_try_] = s_n; f_[n_try_] = f_n; n_try_++; }
                s_hi_ = std::min(s_hi_, s_n);
                // secant: first with the start point (0, f_0), then with the last two passing trials
                Float s_sec;
                if (n_try_<2) s_sec = s_n*(-f_0)/(f_n - f_0);
                else {
                    const Float s_p = s_[n_try_-2], f_p = f_[n_try_-2];
                    s_sec = (f_n!=f_p) ? s_n - f_n*(s_n - s_p)/(f_n - f_p) : -1.0;
                }
                aim_ = (s_sec>0.0 && s_sec<s_hi_) ? s_sec : 0.5*s_hi_;   // bisection if the secant leaves the bracket
                return 1;
            }
            return 2;
        }
    };

    //! kappa = _dt x max over member pairs of max(|v|/|r|, sqrt(G (m_i + m_j) / r^3))
    template <class Tptcl>
    Float calcTimeSyncSecantKappa(const Tptcl* _p, const int _n, const Float _G, const Float _dt) {
        Float wmax = 0.0;
        for (int i=0; i<_n; i++) for (int j=i+1; j<_n; j++) {
            Float dx[3], dv[3];
            for (int k=0; k<3; k++) { dx[k] = _p[j].pos[k]-_p[i].pos[k]; dv[k] = _p[j].vel[k]-_p[i].vel[k]; }
            const Float r2 = dx[0]*dx[0]+dx[1]*dx[1]+dx[2]*dx[2], v2 = dv[0]*dv[0]+dv[1]*dv[1]+dv[2]*dv[2];
            wmax = std::max(wmax, std::max(std::sqrt(v2/r2), std::sqrt(_G*(_p[i].mass+_p[j].mass)/(r2*std::sqrt(r2)))));
        }
        return _dt*wmax;
    }

    //! process-wide counters (sum over all integrators of this thread), for diagnostics
    inline TimeSyncSecantCount& getTimeSyncSecantCountThread() { static thread_local TimeSyncSecantCount c; return c; }

    //! integrateToTime with the secant logic and fallbacks A and B (B only for two members); calls _ar.integrateToTimeCore(t_end, use_secant)
    template <class Tsym>
    auto integrateToTimeSecantWithFallback(Tsym& _ar, const Float _time_end) -> decltype(_ar.integrateToTimeCore(_time_end, false)) {
        auto& par = _ar.manager->time_sync_secant;
        if (!par.enabled) return _ar.integrateToTimeCore(_time_end, false);

        auto& cnt = _ar.profile.time_sync;
        auto& cnt_thread = getTimeSyncSecantCountThread();
        const int n = _ar.particles.getSize();
        const Float dt = _time_end - _ar.getTime();

        // fallback A, and the alternative criterion for the record
        const bool gate_kappa = calcTimeSyncSecantKappa(_ar.particles.getDataAddress(), n, _ar.manager->interaction.gravitational_constant, dt) > par.kappa_max;
        const bool gate_alt = dt*_ar.getTimeSyncSecantG() > _ar.info.ds;
        if (gate_kappa && !gate_alt) { cnt.kappa_only++; cnt_thread.kappa_only++; }
        if (!gate_kappa && gate_alt) { cnt.alt_only++; cnt_thread.alt_only++; }
        if (gate_kappa) {
            cnt.fallback_kappa++; cnt_thread.fallback_kappa++;
            return _ar.integrateToTimeCore(_time_end, false);
        }

        // 3 or more members: secant without fallback B, so no call-start backup
        if (n>2) {
            cnt.secant++; cnt.secant_multi++; cnt_thread.secant++; cnt_thread.secant_multi++;
            return _ar.integrateToTimeCore(_time_end, true);
        }

        // call-start backup: integration data, binary tree (orbits, slow-down), ds and step option
        Float bk[_ar.getBackupDataSize()];
        _ar.backupIntData(bk);
        auto& tree = _ar.info.binarytree;
        typedef typename std::remove_reference<decltype(tree[0])>::type Tree;
        const int n_tree = tree.getSize();
        Tree tree_bk[n_tree];
        for (int i=0; i<n_tree; i++) tree_bk[i] = tree[i];
        const Float ds_bk = _ar.info.ds;
        const auto fix_step_bk = _ar.info.fix_step_option;
        const Float de_bk = _ar.getTimeSyncSecantEnergyError();

        auto bin = _ar.integrateToTimeCore(_time_end, true);

        if (bin.status!=decltype(bin.status)::none) {   // interrupt: the call-start state is not restorable
            cnt.secant++; cnt.check_skipped++; cnt_thread.secant++; cnt_thread.check_skipped++;
            return bin;
        }
        const Float de = std::abs((_ar.getTimeSyncSecantEnergyError() - de_bk)/_ar.getEpot());
        if (!(de > par.energy_error_max)) {
            cnt.secant++; cnt_thread.secant++;
            return bin;
        }

        // fallback B: restore and redo with the original logic; the profile keeps the steps of both runs
        cnt.fallback_energy++; cnt_thread.fallback_energy++;
        const auto steps = _ar.profile.step_count, steps_tsyn = _ar.profile.step_count_tsyn;
        _ar.restoreIntData(bk);
        for (int i=0; i<n_tree; i++) tree[i] = tree_bk[i];
        _ar.info.ds = ds_bk;
        _ar.info.fix_step_option = fix_step_bk;
        bin = _ar.integrateToTimeCore(_time_end, false);
        _ar.profile.step_count += steps;
        _ar.profile.step_count_tsyn += steps_tsyn;
        return bin;
    }
}
