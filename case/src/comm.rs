// SPDX-License-Identifier: AGPL-3.0-or-later
//! Communication between parts of a decomposed mesh. Data structures keep local and halo cells
//! apart from the start; until MPI arrives there is one rank ([`SingleRank`]), which still honours
//! halo plans that point at itself (periodic boundaries).

/// Which local cells each rank sends and into which halo slots each rank's data is received.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct HaloPlan {
    /// (to rank, local cells to send)
    pub sends: Vec<(usize, Vec<usize>)>,
    /// (from rank, halo slots to fill), same order and length as the peer's sends.
    pub recvs: Vec<(usize, Vec<usize>)>,
}

pub trait Comm: Send + Sync {
    fn rank(&self) -> usize;
    fn size(&self) -> usize;
    /// Fill halo values of `data` (`components` values per cell) from their owners.
    fn halo_exchange(&self, plan: &HaloPlan, data: &mut [f64], components: usize);
    /// Element-wise sum over all ranks.
    fn allreduce_sum(&self, v: &mut [f64]);
    /// Element-wise maximum over all ranks.
    fn allreduce_max(&self, v: &mut [f64]);
    fn barrier(&self) {}
}

/// One process, no communication.
#[derive(Clone, Copy, Debug, Default)]
pub struct SingleRank;

impl Comm for SingleRank {
    fn rank(&self) -> usize {
        0
    }
    fn size(&self) -> usize {
        1
    }
    fn halo_exchange(&self, plan: &HaloPlan, data: &mut [f64], components: usize) {
        let n = components.max(1);
        for ((to, send), (from, recv)) in plan.sends.iter().zip(&plan.recvs) {
            assert!(*to == 0 && *from == 0, "a single rank can only exchange with itself");
            assert_eq!(send.len(), recv.len(), "halo plan send/receive lengths differ");
            for (&s, &r) in send.iter().zip(recv) {
                for c in 0..n {
                    data[r * n + c] = data[s * n + c];
                }
            }
        }
    }
    fn allreduce_sum(&self, _: &mut [f64]) {}
    fn allreduce_max(&self, _: &mut [f64]) {}
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn single_rank_periodic() {
        // cells 0..4 local, 4 and 5 are halos copying cells 0 and 3 (periodic ends)
        let mut d = vec![1.0, 10.0, 2.0, 20.0, 3.0, 30.0, 4.0, 40.0, 0.0, 0.0, 0.0, 0.0];
        let plan = HaloPlan { sends: vec![(0, vec![3, 0])], recvs: vec![(0, vec![4, 5])] };
        let c = SingleRank;
        c.halo_exchange(&plan, &mut d, 2);
        assert_eq!(&d[8..], &[4.0, 40.0, 1.0, 10.0]);
        let mut s = [2.0];
        c.allreduce_sum(&mut s);
        assert_eq!((c.rank(), c.size(), s[0]), (0, 1, 2.0));
    }
}
