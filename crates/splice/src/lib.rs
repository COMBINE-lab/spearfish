//! Spliced genome mapping (in development; see the `genome-mapping` branch plan).

// (flate2 is the DEFLATE engine of BAM output only when no feature names another, see `bam`;
// named here so that a build with another engine does not report it as unused)
use flate2 as _;

/// A kernel compiled twice: as written, and again with AVX2 and with AVX-512 allowed, chosen by
/// [`simd_level`] when the program runs. `$body` is an `#[inline(always)]` function; its loops are plain and the compiler
/// vectorizes them for whichever instruction set the copy is built for.
macro_rules! avx2_variant {
    ($(#[$meta:meta])* $vis:vis fn $name:ident = $body:ident, $avx:ident ($($a:ident : $t:ty),* $(,)?) -> $r:ty) => {
        #[cfg(target_arch = "x86_64")]
        #[allow(clippy::too_many_arguments)]
        mod $avx {
            #[allow(unused_imports)]
            use super::*;
            #[target_feature(enable = "avx2")]
            pub(super) unsafe fn avx2($($a: $t),*) -> $r {
                $body($($a),*)
            }
            #[target_feature(enable = "avx512f,avx512bw,avx512vl,avx512dq")]
            pub(super) unsafe fn avx512($($a: $t),*) -> $r {
                $body($($a),*)
            }
        }
        $(#[$meta])*
        #[inline]
        $vis fn $name($($a: $t),*) -> $r {
            #[cfg(target_arch = "x86_64")]
            match $crate::simd_level() {
                // SAFETY: the level says AVX-512 F, BW and VL are there, and DQ was just detected.
                lcp_core::simd::Level::Avx512 if std::is_x86_feature_detected!("avx512dq") => {
                    return unsafe { $avx::avx512($($a),*) };
                }
                // SAFETY: both levels include AVX2.
                lcp_core::simd::Level::Avx512 | lcp_core::simd::Level::Avx2 => {
                    return unsafe { $avx::avx2($($a),*) };
                }
                _ => {}
            }
            $body($($a),*)
        }
    };
}

/// The SIMD level the kernels of this crate run at: `lcp_core::simd::active` (what the
/// processor has, lowered by `SPEARFISH_SIMD` if set). Tests force a level on their thread.
#[inline]
pub(crate) fn simd_level() -> lcp_core::simd::Level {
    use lcp_core::simd::Level;
    use std::sync::atomic::{AtomicU8, Ordering};
    #[cfg(test)]
    if let Some(l) = FORCE_LEVEL.with(|f| f.get()) {
        return l;
    }
    // (kept here as a number: the kernels ask once a row, and this is one load)
    static LEVEL: AtomicU8 = AtomicU8::new(u8::MAX);
    match Level::ALL.get(LEVEL.load(Ordering::Relaxed) as usize) {
        Some(&l) => l,
        None => {
            let l = lcp_core::simd::active();
            let at = Level::ALL.iter().position(|&x| x == l).unwrap_or(0);
            LEVEL.store(at as u8, Ordering::Relaxed);
            l
        }
    }
}

#[cfg(test)]
thread_local! {
    static FORCE_LEVEL: std::cell::Cell<Option<lcp_core::simd::Level>> = const { std::cell::Cell::new(None) };
}

/// Runs `f` with the kernels on this thread at `level` (which the processor must support).
#[cfg(test)]
pub(crate) fn at_level<R>(level: lcp_core::simd::Level, f: impl FnOnce() -> R) -> R {
    assert!(lcp_core::simd::detected().includes(level));
    let old = FORCE_LEVEL.with(|x| x.replace(Some(level)));
    let r = f();
    FORCE_LEVEL.with(|x| x.set(old));
    r
}

pub mod bam;
pub mod base;
pub mod dna;
pub mod dna_tags;
mod gap;
pub mod index;
pub mod junctions;
mod levels;
pub mod map;
mod rows;
pub mod wave;
