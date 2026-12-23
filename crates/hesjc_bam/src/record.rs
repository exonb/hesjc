//! Zero-copy view of one BAM alignment record (the bytes after `block_size`).

#[derive(Clone, Copy)]
pub struct Record<'a>(pub &'a [u8]);

/// The auxiliary fields of a record (`Record::auxs`).
pub struct AuxIter<'a> {
    b: &'a [u8],
    o: usize,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Aux<'a> {
    Int(i64),
    Char(u8),
    Float(f32),
    Str(&'a [u8]),
    Other,
}

pub const CIGAR_M: u8 = 0;
pub const CIGAR_I: u8 = 1;
pub const CIGAR_D: u8 = 2;
pub const CIGAR_N: u8 = 3;
pub const CIGAR_S: u8 = 4;
pub const CIGAR_H: u8 = 5;
pub const CIGAR_P: u8 = 6;
pub const CIGAR_EQ: u8 = 7;
pub const CIGAR_X: u8 = 8;

pub mod flag {
    pub const PAIRED: u16 = 0x1;
    pub const PROPER_PAIR: u16 = 0x2;
    pub const UNMAPPED: u16 = 0x4;
    pub const MATE_UNMAPPED: u16 = 0x8;
    pub const REVERSE: u16 = 0x10;
    pub const MATE_REVERSE: u16 = 0x20;
    pub const READ1: u16 = 0x40;
    pub const READ2: u16 = 0x80;
    pub const SECONDARY: u16 = 0x100;
    pub const QCFAIL: u16 = 0x200;
    pub const DUP: u16 = 0x400;
    pub const SUPPLEMENTARY: u16 = 0x800;
}

#[inline]
fn i32_at(b: &[u8], o: usize) -> i32 {
    i32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]])
}
#[inline]
fn u16_at(b: &[u8], o: usize) -> u16 {
    u16::from_le_bytes([b[o], b[o + 1]])
}

impl<'a> Record<'a> {
    #[inline]
    pub fn ref_id(&self) -> i32 {
        i32_at(self.0, 0)
    }
    /// 0-based leftmost position.
    #[inline]
    pub fn pos(&self) -> i32 {
        i32_at(self.0, 4)
    }
    #[inline]
    fn l_read_name(&self) -> usize {
        self.0[8] as usize
    }
    #[inline]
    pub fn mapq(&self) -> u8 {
        self.0[9]
    }
    #[inline]
    pub fn n_cigar(&self) -> usize {
        u16_at(self.0, 12) as usize
    }
    #[inline]
    pub fn flag(&self) -> u16 {
        u16_at(self.0, 14)
    }
    #[inline]
    pub fn l_seq(&self) -> usize {
        i32_at(self.0, 16) as usize
    }
    #[inline]
    pub fn mate_ref_id(&self) -> i32 {
        i32_at(self.0, 20)
    }
    #[inline]
    pub fn mate_pos(&self) -> i32 {
        i32_at(self.0, 24)
    }
    #[inline]
    pub fn tlen(&self) -> i32 {
        i32_at(self.0, 28)
    }

    /// Read name without the trailing NUL.
    #[inline]
    pub fn name(&self) -> &'a [u8] {
        let n = self.l_read_name();
        &self.0[32..32 + n.saturating_sub(1)]
    }

    #[inline]
    fn cigar_off(&self) -> usize {
        32 + self.l_read_name()
    }

    /// Iterate CIGAR as (op, len).
    #[inline]
    pub fn cigar(&self) -> impl Iterator<Item = (u8, u32)> + 'a {
        let o = self.cigar_off();
        let c = &self.0[o..o + 4 * self.n_cigar()];
        c.chunks_exact(4).map(|x| {
            let v = u32::from_le_bytes([x[0], x[1], x[2], x[3]]);
            ((v & 0xf) as u8, v >> 4)
        })
    }

    /// Base `i` of the read (4-bit code: 1 A, 2 C, 4 G, 8 T, 15 N; others IUPAC).
    #[inline]
    pub fn base4(&self, i: usize) -> u8 {
        let b = self.0[self.cigar_off() + 4 * self.n_cigar() + i / 2];
        if i % 2 == 0 { b >> 4 } else { b & 0xf }
    }

    /// Phred base qualities (0xff each when absent).
    #[inline]
    pub fn qual(&self) -> &'a [u8] {
        let l = self.l_seq();
        let o = self.cigar_off() + 4 * self.n_cigar() + (l + 1) / 2;
        &self.0[o..o + l]
    }

    fn aux_off(&self) -> usize {
        let l = self.l_seq();
        self.cigar_off() + 4 * self.n_cigar() + (l + 1) / 2 + l
    }

    /// The auxiliary fields in their order (tag, value); a field it cannot read ends them.
    pub fn auxs(&self) -> AuxIter<'a> {
        AuxIter { b: self.0, o: self.aux_off() }
    }

    /// Look up an auxiliary tag.
    pub fn aux(&self, tag: [u8; 2]) -> Option<Aux<'a>> {
        self.auxs().find(|x| x.0 == tag).map(|x| x.1)
    }

    pub fn aux_int(&self, tag: [u8; 2]) -> Option<i64> {
        match self.aux(tag)? {
            Aux::Int(v) => Some(v),
            _ => None,
        }
    }

    /// Reference length covered by M/D/N/=/X.
    pub fn ref_len(&self) -> i64 {
        self.cigar()
            .filter(|(op, _)| matches!(*op, CIGAR_M | CIGAR_D | CIGAR_N | CIGAR_EQ | CIGAR_X))
            .map(|(_, l)| l as i64)
            .sum()
    }
}

impl<'a> Iterator for AuxIter<'a> {
    type Item = ([u8; 2], Aux<'a>);
    fn next(&mut self) -> Option<Self::Item> {
        let (b, o) = (self.b, self.o);
        if o + 3 > b.len() {
            return None;
        }
        // a field it cannot read ends the fields
        self.o = b.len();
        let (t, ty, o) = ([b[o], b[o + 1]], b[o + 2], o + 3);
        let fixed = match ty {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'B' => 5,
            _ => 0,
        };
        if o + fixed > b.len() {
            return None;
        }
        let (val, size) = match ty {
            b'A' => (Aux::Char(b[o]), 1),
            b'c' => (Aux::Int(b[o] as i8 as i64), 1),
            b'C' => (Aux::Int(b[o] as i64), 1),
            b's' => (Aux::Int(u16_at(b, o) as i16 as i64), 2),
            b'S' => (Aux::Int(u16_at(b, o) as i64), 2),
            b'i' => (Aux::Int(i32_at(b, o) as i64), 4),
            b'I' => (Aux::Int(i32_at(b, o) as u32 as i64), 4),
            b'f' => (Aux::Float(f32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]])), 4),
            b'Z' | b'H' => {
                let end = b[o..].iter().position(|&c| c == 0)?;
                (Aux::Str(&b[o..o + end]), end + 1)
            }
            b'B' => {
                let n = i32_at(b, o + 1) as usize;
                let w = match b[o] {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    _ => 4,
                };
                (Aux::Other, 5 + n * w)
            }
            _ => return None,
        };
        self.o = o + size;
        Some((t, val))
    }
}
