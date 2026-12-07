#pragma once
// Hermite neighbour force with the single j list stored as blocks of 4 j (array of structures of arrays) for a
// 4-wide force kernel. Used only with -DHERMITE_NB_Q. The interaction class Tacc provides
//   Tacc::QBlk                                    block of 4 j: x y z vx vy vz m rin rout norm coff potoff crit pm
//                                                 (arrays of 4 double), id[4], j[4] (particle index), flag[4]
//   Tacc::qSet(block, lane, pred, crit, flag, mass, index)          fill one lane
//   interaction.calcAccJerkSingleListQ(fi, pi, pid, blocks, n, r2)  force of the whole list on i, r^2 per j
#ifdef HERMITE_NB_Q
#include <vector>
#include "Common/Float.h"
#include "Hermite/neighbor.h"

namespace H4 {
    template <class Tacc>
    struct NBQList {
        std::vector<typename Tacc::QBlk> blk; // list position k = lane k&3 of block k>>2
        std::vector<Float> r2;                // r^2 per list position, from the kernel
        std::vector<int> pos;                 // particle index -> list position
        bool fresh = false;                   // filled by predictAll for the next calcAccJerkNBList

        void resize(const int _n, const int _n_particle) {
            if ((int)blk.size()*4 < _n) blk.resize((_n+3)/4);
            if ((int)r2.size() < _n+4) r2.resize(_n+4);
            if ((int)pos.size() < _n_particle) pos.resize(_n_particle);
        }

        template <class Tpred, class Tnb>
        void set(const int _k, const int _i, const Tpred& _pred, const Tnb& _nb, const Float _mass) {
            Tacc::qSet(blk[_k>>2], _k&3, _pred, _nb.r_neighbor_crit_sq, _nb.initial_step_flag, _mass, _i);
            pos[_i] = _k;
        }

        //! fill all list positions (when calcAccJerkNBList is called without predictAll before it)
        template <class Tpred, class Tnb, class Tptcl>
        void fill(const int* _index, const int _n, const Tpred* _pred, const Tnb* _nb, const Tptcl* _ptcl, const int _n_particle) {
            resize(_n, _n_particle);
            for (int k=0; k<_n; k++) {
                const int i = _index[k];
                set(k, i, _pred[i], _nb[i], _ptcl[i].mass);
            }
        }

        //! the neighbour flag of particle _i changed (the original loop reads it live)
        void setFlag(const int _i, const bool _flag) { blk[pos[_i]>>2].flag[pos[_i]&3] = _flag; }

        //! same as Neighbor::checkAndAddNeighborSingle with the j data taken from the block
        template <class Tparticle, class Tp>
        static void checkAndAddNeighbor(Neighbor<Tparticle>& _nbi, const Float _r2, Tp& _particle, const Float _crit_sq, const bool _init_flag, const Float _mass, const int _index) {
            if (_r2<std::max(_nbi.r_neighbor_crit_sq,_crit_sq)) {
                _nbi.neighbor_address.addMember(NBAdr<Tparticle>(&_particle, _index));
                _nbi.n_neighbor_single++;
            }
            // mass weighted nearest neigbor
            const Float mass = _mass;
            if (_r2*_nbi.r_min_mass < _nbi.r_min_sq*mass) {
                _nbi.r_min_sq = _r2;
                _nbi.r_min_index = _index;
                _nbi.r_min_mass = mass;
            }
            // minimum mass
            if(_nbi.mass_min>mass) {
                _nbi.mass_min = mass;
                _nbi.mass_min_index = _index;
            }
            // if neighbor step need update, also set update flag for i particle
            if(_init_flag) _nbi.initial_step_flag = true;
        }

        //! force from the whole single list on i (one kernel call) and the neighbour bookkeeping per j, in list order
        template <class Tpi, class Tparticle, class Tptcl>
        void calcAccJerkNB(Tacc& _interaction, ForceH4& _fi, Neighbor<Tparticle>& _nbi, const Tpi& _pi, const int _pid, const int _n, Tptcl* _ptcl) {
            const auto* q = blk.data();
            Float* r2l = r2.data();
            _interaction.calcAccJerkSingleListQ(_fi, _pi, _pid, q, _n, r2l);
            for (int i=0; i<_n; i++) {
                const auto& b = q[i>>2];
                const int l = i&3;
                if (_pid==b.id[l]) continue;
                if (b.m[l]==0) continue;
                const Float r2i = r2l[i];
                ASSERT(r2i>0.0);
                const int j = b.j[l];
                checkAndAddNeighbor(_nbi, r2i, _ptcl[j], b.crit[l], b.flag[l], b.pm[l], j);
            }
        }
    };
}
#endif
