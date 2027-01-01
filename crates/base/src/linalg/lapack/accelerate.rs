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
