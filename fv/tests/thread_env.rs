// SPDX-License-Identifier: AGPL-3.0-or-later
//! `RAYON_NUM_THREADS` decides how many threads the finite-volume solver takes when the case
//! sets none, on every platform. A test of its own: it sets the variable for the whole process.

use fluidcraft_fv::cores::{auto_threads, pool, pool_leaving};

#[test]
fn rayon_num_threads_decides_the_automatic_pool() {
    std::env::set_var("RAYON_NUM_THREADS", "3");
    assert_eq!(auto_threads(), 3);
    assert_eq!(pool(None, "t").unwrap().current_num_threads(), 3);
    // a number you set is the number of threads: a background job leaves none of them free
    assert_eq!(pool_leaving(None, "t", 1).unwrap().current_num_threads(), 3);
    // the case's own setting goes before it
    assert_eq!(pool(Some(2), "t").unwrap().current_num_threads(), 2);
}
