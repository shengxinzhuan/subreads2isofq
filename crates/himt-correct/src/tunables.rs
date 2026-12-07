//! Runtime overrides for the CLR preset (reads-ec-clr fork).
//!
//! Defaults reproduce the upstream hifiasm constants exactly, so behavior is
//! unchanged unless the `--clr` CLI (or the individual override flags) sets
//! them once at startup. Values are process-global because the consuming
//! code paths (seed-window DP, overlap span gate, ONT read filter) sit deep
//! below the config plumbing.

use std::sync::atomic::{AtomicI32, AtomicU64, Ordering};

/// 0 => upstream `THRESHOLD_MAX_SIZE` (31)
static THRE_MAX: AtomicI32 = AtomicI32::new(0);
/// f64 bits; 0 => upstream `OVERLAP_THRESHOLD_HIFI_FILTER` (0.9)
static OVL_FRAC_BITS: AtomicU64 = AtomicU64::new(0);
/// -1 => upstream ONT read filter minimum length (1000)
static READ_MIN_LEN: AtomicI32 = AtomicI32::new(-1);
/// -1 => upstream ONT read filter minimum mean Q (10)
static READ_MIN_Q: AtomicI32 = AtomicI32::new(-1);

pub fn set_thre_max(v: i32) {
    THRE_MAX.store(v, Ordering::Relaxed);
}
pub fn set_ovl_frac(v: f64) {
    OVL_FRAC_BITS.store(v.to_bits(), Ordering::Relaxed);
}
pub fn set_read_min_len(v: i32) {
    READ_MIN_LEN.store(v, Ordering::Relaxed);
}
pub fn set_read_min_q(v: i32) {
    READ_MIN_Q.store(v, Ordering::Relaxed);
}

pub fn thre_max() -> i32 {
    let v = THRE_MAX.load(Ordering::Relaxed);
    if v > 0 { v } else { 31 }
}

pub fn ovl_frac() -> f64 {
    let b = OVL_FRAC_BITS.load(Ordering::Relaxed);
    if b != 0 { f64::from_bits(b) } else { 0.9 }
}

pub fn read_min_len() -> usize {
    let v = READ_MIN_LEN.load(Ordering::Relaxed);
    if v >= 0 { v as usize } else { 1000 }
}

pub fn read_min_q() -> u64 {
    let v = READ_MIN_Q.load(Ordering::Relaxed);
    if v >= 0 { v as u64 } else { 10 }
}
