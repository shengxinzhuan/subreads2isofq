//! Alignment operation trace ("cigar") data structures.
//!
//! Port of hifiasm 0.25.0's trace handling (`Levenshtein_distance.h:517-540`).
//! hifiasm encodes cigars as packed `u16` words `(op << 14) | len` with runs
//! split every `0x3fff` bases (`push_trace`, `Levenshtein_distance.h:522-531`,
//! and `pop_trace`, `:533-540`). This port uses a structural representation
//! instead: a flat list of `(op, len)` runs with **no length cap** — runs are
//! unbounded and merged with the previous run when the op is equal. This is
//! the only intentional deviation from the C layout (the `0x3fff` word-split
//! was an encoding detail of the packed format, not a semantic requirement).

/// Alignment operation, following the hifiasm convention relative to the TEXT
/// sequence (`tstr` in the C code):
///
/// * `M` — match: consumes one base of both pattern and text (bases equal).
/// * `S` — substitution/mismatch: consumes one base of both (bases differ).
/// * `I` — "more pattern" (`MOR_YP`): insertion with respect to the text;
///   consumes one base of the PATTERN only.
/// * `D` — "more text" (`MOR_XT`): deletion with respect to the text;
///   consumes one base of the TEXT only.
///
/// (hifiasm: `EAC_M`/`MIS_M`/`MOR_YP`/`MOR_XT`, `Levenshtein_distance.h:517-520`)
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Op {
    M,
    S,
    I,
    D,
}

impl Op {
    /// Numeric op code used by the hifiasm traceback
    /// (`0=M, 1=S, 2=I "more pattern", 3=D "more text"`).
    #[inline]
    pub(crate) const fn from_code(code: i32) -> Self {
        match code {
            1 => Op::S,
            2 => Op::I,
            3 => Op::D,
            _ => Op::M,
        }
    }

    /// Single-character CIGAR code, matching the hifiasm dump convention
    /// (`"MXID"[op]`).
    #[inline]
    pub(crate) const fn op_char(self) -> char {
        match self {
            Op::M => 'M',
            Op::S => 'X',
            Op::I => 'I',
            Op::D => 'D',
        }
    }
}

/// One run of identical alignment operations.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Run {
    pub op: Op,
    pub len: u32,
}

/// An ordered list of alignment runs (a cigar).
///
/// Unlike the C `asg16_v`, runs are never split at `0x3fff`; see module docs.
#[derive(Clone, Default, Debug)]
pub struct Trace {
    pub runs: Vec<Run>,
}

impl Trace {
    /// Append `len` copies of `op`, merging with the previous run when the op
    /// is equal. A `len` of 0 is a no-op.
    ///
    /// (hifiasm: `push_trace`, `Levenshtein_distance.h:522-531`; the C version
    /// additionally splits runs at `0x3fff` to fit the u16 word encoding —
    /// this port keeps runs unbounded.)
    pub fn push(&mut self, op: Op, len: u32) {
        if len == 0 {
            return;
        }
        if let Some(last) = self.runs.last_mut()
            && last.op == op
        {
            last.len += len;
            return;
        }
        self.runs.push(Run { op, len });
    }

    /// Iterate over `(op, len)` runs in order.
    pub fn iter(&self) -> impl Iterator<Item = (Op, u32)> + '_ {
        self.runs.iter().map(|r| (r.op, r.len))
    }

    /// Pop-style cursor: read the merged run starting at word index `i` and
    /// return it together with the index of the next unmerged run. Consecutive
    /// same-op runs are merged, mirroring `pop_trace`.
    ///
    /// (hifiasm: `pop_trace`, `Levenshtein_distance.h:533-540`)
    pub fn pop_run(&self, i: usize) -> (Run, usize) {
        let first = self.runs[i];
        let mut len = first.len;
        let mut j = i + 1;
        while j < self.runs.len() && self.runs[j].op == first.op {
            len += self.runs[j].len;
            j += 1;
        }
        (Run { op: first.op, len }, j)
    }

    /// Total bases consumed on each side: `(x_len, y_len)` where `x_len`
    /// counts ops consuming the TEXT (`M`/`S`/`D`) and `y_len` counts ops
    /// consuming the PATTERN (`M`/`S`/`I`).
    pub fn len_ops(&self) -> (u32, u32) {
        let mut x_len = 0u32;
        let mut y_len = 0u32;
        for r in &self.runs {
            match r.op {
                Op::M | Op::S => {
                    x_len += r.len;
                    y_len += r.len;
                }
                Op::D => x_len += r.len,
                Op::I => y_len += r.len,
            }
        }
        (x_len, y_len)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn push_merges_same_op() {
        let mut t = Trace::default();
        t.push(Op::M, 3);
        t.push(Op::M, 4);
        t.push(Op::S, 2);
        t.push(Op::M, 1);
        t.push(Op::I, 0); // no-op
        assert_eq!(
            t.iter().collect::<Vec<_>>(),
            vec![(Op::M, 7), (Op::S, 2), (Op::M, 1)]
        );
        assert_eq!(t.len_ops(), (3 + 4 + 2 + 1, 3 + 4 + 2 + 1));
    }

    #[test]
    fn pop_run_merges_consecutive() {
        // simulate what the C word-split encoding would produce
        let mut t = Trace::default();
        t.push(Op::M, 5);
        t.push(Op::M, 6); // would be a second word in C
        t.push(Op::I, 2);
        t.push(Op::D, 1);
        let (r, ni) = t.pop_run(0);
        assert_eq!(r, Run { op: Op::M, len: 11 });
        assert_eq!(ni, 1);
        let (r, ni) = t.pop_run(ni);
        assert_eq!(r, Run { op: Op::I, len: 2 });
        assert_eq!(ni, 2);
        let (r, ni) = t.pop_run(ni);
        assert_eq!(r, Run { op: Op::D, len: 1 });
        assert_eq!(ni, 3);
    }
}
