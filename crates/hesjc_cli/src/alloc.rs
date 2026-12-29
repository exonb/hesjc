//! mimalloc as the global allocator. The `mimalloc` crate asks for every block through the aligned entry points, whose fast
//! path misses for most small sizes; alignments up to 8 hold for every mimalloc block, so those go through the plain ones.
use libmimalloc_sys as mi;
use std::alloc::{GlobalAlloc, Layout};

pub struct Mi;

const PLAIN: usize = 8;

// SAFETY: mimalloc blocks are aligned to at least 8 bytes; larger alignments use the aligned functions.
unsafe impl GlobalAlloc for Mi {
    #[inline]
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        unsafe { (if l.align() <= PLAIN { mi::mi_malloc(l.size()) } else { mi::mi_malloc_aligned(l.size(), l.align()) }) as *mut u8 }
    }
    #[inline]
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        unsafe { (if l.align() <= PLAIN { mi::mi_zalloc(l.size()) } else { mi::mi_zalloc_aligned(l.size(), l.align()) }) as *mut u8 }
    }
    #[inline]
    unsafe fn dealloc(&self, p: *mut u8, _: Layout) {
        unsafe { mi::mi_free(p as *mut _) }
    }
    #[inline]
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        unsafe { (if l.align() <= PLAIN { mi::mi_realloc(p as *mut _, n) } else { mi::mi_realloc_aligned(p as *mut _, n, l.align()) }) as *mut u8 }
    }
}
