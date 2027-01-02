// SPDX-License-Identifier: LGPL-3.0-or-later
//! Apple Accelerate's LP64 LAPACK API (macOS 13.3 and later). Only use it where the
//! per-thread BLAS controls are available, so a solver cannot take over the whole machine.

use super::{FInt, Lapack, L};
use std::ffi::{c_char, c_int, c_uint, c_void};

#[link(name = "Accelerate", kind = "framework")]
extern "C" {
    fn dlsym(handle: *mut c_void, name: *const c_char) -> *mut c_void;
}

// The SDK's ACCELERATE_NEW_LAPACK names have a $NEWLAPACK suffix. Their C
// prototypes omit the trailing Fortran character lengths our Linux ABI expects.
macro_rules! lapack {
    ($name:ident($($arg:ident: $ty:ty),+); $($len:ty),+) => {
        unsafe extern "C" fn $name($($arg: $ty,)+ $(_: $len),+) {
            extern "C" {
                #[link_name = concat!(stringify!($name), "$NEWLAPACK")]
                fn apple($($arg: $ty),+);
            }
            // SAFETY: same LP64 arguments and workspace as the checked LapackEig call.
            unsafe { apple($($arg),+) }
        }
    };
}

lapack!(dsytrd(uplo: *const c_char, n: *const FInt, a: *mut f64, lda: *const FInt, d: *mut f64,
    e: *mut f64, tau: *mut f64, work: *mut f64, lwork: *const FInt, info: *mut FInt); L);
lapack!(dstedc(compz: *const c_char, n: *const FInt, d: *mut f64, e: *mut f64, z: *mut f64,
    ldz: *const FInt, work: *mut f64, lwork: *const FInt, iwork: *mut FInt, liwork: *const FInt,
    info: *mut FInt); L);
lapack!(dormtr(side: *const c_char, uplo: *const c_char, trans: *const c_char, m: *const FInt,
    n: *const FInt, a: *mut f64, lda: *const FInt, tau: *const f64, c: *mut f64, ldc: *const FInt,
    work: *mut f64, lwork: *const FInt, info: *mut FInt); L, L, L);
lapack!(dsygst(itype: *const FInt, uplo: *const c_char, n: *const FInt, a: *mut f64, lda: *const FInt,
    b: *const f64, ldb: *const FInt, info: *mut FInt); L);
lapack!(dtrsm(side: *const c_char, uplo: *const c_char, trans: *const c_char, diag: *const c_char,
    m: *const FInt, n: *const FInt, alpha: *const f64, a: *const f64, lda: *const FInt,
    b: *mut f64, ldb: *const FInt); L, L, L, L);

lapack!(dsyrk(uplo: *const c_char, trans: *const c_char, n: *const FInt, k: *const FInt, alpha: *const f64,
    a: *const f64, lda: *const FInt, beta: *const f64, c: *mut f64, ldc: *const FInt); L,L);

type Get = unsafe extern "C" fn() -> c_uint;
type Set = unsafe extern "C" fn(c_uint) -> c_int;

pub(super) struct Threading {
    get: Get,
    set: Set,
}

pub(super) fn linked() -> Option<Lapack> {
    // The framework is linked at build time. Look up only these macOS 15 symbols in
    // the loaded image set (Darwin RTLD_DEFAULT), so macOS 14 keeps the faer solver.
    let default = -2isize as *mut c_void;
    // SAFETY: fixed C names, matching Accelerate/thread_api.h, framework lives for the process.
    let threading = unsafe {
        let get = dlsym(default, c"BLASGetThreading".as_ptr());
        let set = dlsym(default, c"BLASSetThreading".as_ptr());
        if get.is_null() || set.is_null() {
            return None;
        }
        Threading {
            get: std::mem::transmute::<*mut c_void, Get>(get),
            set: std::mem::transmute::<*mut c_void, Set>(set),
        }
    };
    Some(Lapack {
        name: "accelerate",
        info: "Apple Accelerate, LP64, single-threaded".into(),
        dsytrd,
        dstedc,
        dormtr,
        dsygst,
        dtrsm,
        threading,
    })
}

struct Restore(Set, c_uint);

impl Drop for Restore {
    fn drop(&mut self) {
        // SAFETY: restore the mode read on this same thread, including on unwind.
        unsafe { (self.0)(self.1) };
    }
}

impl Lapack {
    pub(super) fn with_threads<T>(&self, _threads: usize, f: impl FnOnce() -> Result<T, String>) -> Result<T, String> {
        // Accelerate offers automatic or single-threaded execution, no numeric cap.
        // Keep within any calculator budget, including parallel Hessian workers.
        const SINGLE_THREADED: c_uint = 1;
        // SAFETY: both APIs affect only the calling thread. A failed setting falls back to faer.
        let _restore = unsafe {
            let previous = (self.threading.get)();
            if (self.threading.set)(SINGLE_THREADED) != 0 {
                return Err("Accelerate could not limit its thread count".into());
            }
            Restore(self.threading.set, previous)
        };
        f()
    }
}

#[test]
fn restores_threading_after_solver_errors() {
    let Some(lib) = linked() else { return };
    // SAFETY: getter has no preconditions.
    let mode = || unsafe { (lib.threading.get)() };
    let before = mode();
    let result: Result<(), String> = lib.with_threads(4, || {
        assert_eq!(mode(), 1);
        Err("test".into())
    });
    assert_eq!(result.unwrap_err(), "test");
    assert_eq!(mode(), before);
}

/// Closed-shell density with uniform occupation, using the occupied columns directly.
pub(in crate::linalg) fn density(c: faer::MatRef<'_, f64>, w: &[f64], out: &mut faer::Mat<f64>) -> bool {
    let n = c.nrows();
    if n < 200 || w.is_empty() || !w.iter().all(|&v| v == 2.0) {
        return false;
    }
    let Ok(Some(lib)) = Lapack::from_env() else {
        return false;
    };
    let Some(c) = c.try_as_col_major() else {
        return false;
    };
    assert!(w.len() <= c.ncols() && out.shape() == (n, n));
    let Ok(lda) = FInt::try_from(c.col_stride()) else {
        return false;
    };
    let (Ok(n), Ok(k), Ok(ldc)) = (FInt::try_from(n), FInt::try_from(w.len()), FInt::try_from(out.col_stride())) else {
        return false;
    };
    if lda < n {
        return false;
    }
    lib.with_threads(1, || {
        // SAFETY: column-major c has at least k columns, out is n x n and fully
        // initialized. The lower triangle is overwritten without reading it.
        unsafe {
            dsyrk(
                &(b'L' as c_char),
                &(b'N' as c_char),
                &n,
                &k,
                &2.0,
                c.as_ptr(),
                &lda,
                &0.0,
                out.as_mut().as_ptr_mut(),
                &ldc,
                1,
                1,
            )
        }
        Ok(())
    })
    .is_ok()
}

#[test]
fn density_uses_only_doubly_occupied_columns() {
    if linked().is_none() {
        return;
    }
    let (n, k) = (211, 93);
    let coeff = faer::Mat::from_fn(n, n, |i, j| if j < k { ((i * 11 + j * 13) % 41) as f64 / 41.0 } else { f64::NAN });
    let mut out = faer::Mat::zeros(n, n);
    let mut weights = vec![2.0; k];
    assert!(density(coeff.as_ref(), &weights, &mut out));
    for j in 0..n {
        for i in j..n {
            let expected: f64 = (0..k).map(|r| 2.0 * coeff[(i, r)] * coeff[(j, r)]).sum();
            assert!((out[(i, j)] - expected).abs() < 1e-12);
        }
    }
    weights[k - 1] = 1.999999;
    assert!(!density(coeff.as_ref(), &weights, &mut out));
    assert!(!density(coeff.transpose(), &vec![2.0; k], &mut out));
}
