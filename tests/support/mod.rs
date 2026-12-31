// SPDX-License-Identifier: AGPL-3.0-only

//! Helpers shared by integration tests.

/// Answer of [`implements!`] for a type that lacks the bound.
pub(crate) trait NotImplemented {
    const YES: bool = false;
}

impl<T: ?Sized> NotImplemented for T {}

/// `true` when `$type` implements `$bound`.
///
/// An inherent constant wins over the blanket trait constant only when its
/// bound holds, so a missing implementation is an ordinary `false`. Unlike a
/// `compile_fail` example, the result cannot hide an unrelated compile error.
macro_rules! implements {
    ($type:ty: $($bound:tt)+) => {{
        use $crate::support::NotImplemented as _;
        // The fallback below is unused whenever the bound holds.
        const _: bool = <()>::YES;
        struct Probe<T: ?Sized>(core::marker::PhantomData<T>);
        // Unused by design whenever the bound does not hold.
        #[allow(dead_code)]
        impl<T: ?Sized + $($bound)+> Probe<T> {
            const YES: bool = true;
        }
        <Probe<$type>>::YES
    }};
}
pub(crate) use implements;
