//! Spliced genome mapping (in development; see the `genome-mapping` branch plan).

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
    #[cfg(test)]
    if let Some(l) = FORCE_LEVEL.with(|f| f.get()) {
        return l;
    }
    lcp_core::simd::active()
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
mod gap;
pub mod index;
pub mod junctions;
pub mod map;
mod rows;
