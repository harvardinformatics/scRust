//! gzip decompression (RFC 1952 members holding RFC 1951 DEFLATE streams), in the standard
//! library only, for the 10x Matrix Market files (`matrix.mtx.gz`, `barcodes.tsv.gz`,
//! `features.tsv.gz`). Concatenated members are decoded in turn; each member's CRC-32 and length
//! are checked.
//!
//! Huffman codes are decoded through a table indexed by the next 10 bits, falling back to a
//! canonical bit-by-bit decode for longer codes.

use std::fmt;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GzError(pub String);

impl fmt::Display for GzError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "gzip: {}", self.0)
    }
}

impl std::error::Error for GzError {}

fn err<T>(m: &str) -> Result<T, GzError> {
    Err(GzError(m.to_string()))
}

/// True if `bytes` starts with the gzip magic number.
pub fn is_gzip(bytes: &[u8]) -> bool {
    bytes.len() >= 2 && bytes[0] == 0x1f && bytes[1] == 0x8b
}

/// Decompresses every gzip member in `bytes`.
pub fn gunzip(bytes: &[u8]) -> Result<Vec<u8>, GzError> {
    let mut out = Vec::with_capacity(bytes.len() * 4);
    let mut pos = 0;
    while pos < bytes.len() {
        // trailing zero padding after the last member is tolerated, as gzip does
        if bytes[pos..].iter().all(|&b| b == 0) && pos > 0 {
            break;
        }
        let start = out.len();
        let mut w = Whole { out: &mut out, start };
        let (next, crc, isize) = member(bytes, pos, &mut w)?;
        if crc32(&out[start..]) != crc {
            return err("CRC-32 mismatch");
        }
        if (out.len() - start) as u32 != isize {
            return err("length mismatch");
        }
        pos = next;
    }
    Ok(out)
}

/// Decompresses every gzip member in `bytes` as a stream: `sink` gets the text in consecutive
/// pieces of about [`STREAM_PIECE`] bytes, never the whole of it, and returns false to stop
/// early (then the rest is neither decoded nor checked). Each member's CRC-32 and length are
/// checked as with [`gunzip`].
pub fn gunzip_stream(bytes: &[u8], sink: &mut dyn FnMut(&[u8]) -> bool) -> Result<(), GzError> {
    let mut pos = 0;
    while pos < bytes.len() {
        if bytes[pos..].iter().all(|&b| b == 0) && pos > 0 {
            break;
        }
        let mut st = Stream { buf: Vec::with_capacity(STREAM_PIECE + HISTORY + MAX_COPY), member: 0, crc: 0, sink, stopped: false };
        let (next, crc, isize) = match member(bytes, pos, &mut st) {
            Err(_) if st.stopped => return Ok(()),
            r => r?,
        };
        let rest = std::mem::take(&mut st.buf);
        st.emit(&rest);
        if st.stopped {
            return Ok(());
        }
        if st.crc != crc {
            return err("CRC-32 mismatch");
        }
        if st.member as u32 != isize {
            return err("length mismatch");
        }
        pos = next;
    }
    Ok(())
}

/// Bytes [`gunzip_stream`] hands on at a time.
pub const STREAM_PIECE: usize = 1 << 22;
/// DEFLATE's window: what a stream keeps of the text already handed on.
const HISTORY: usize = 1 << 15;
const MAX_COPY: usize = 258;

/// Where decoded bytes go: the whole text, or a window over a stream.
trait Output {
    fn push(&mut self, b: u8);
    /// Copies `len` bytes from `d` back (they may overlap the copy).
    fn copy(&mut self, d: usize, len: usize) -> Result<(), GzError>;
    /// Whether the consumer wants no more (decoding stops with an error the caller ignores).
    fn stopped(&self) -> bool {
        false
    }
}

struct Whole<'a> {
    out: &'a mut Vec<u8>,
    start: usize,
}

impl Output for Whole<'_> {
    #[inline]
    fn push(&mut self, b: u8) {
        self.out.push(b);
    }

    #[inline]
    fn copy(&mut self, d: usize, len: usize) -> Result<(), GzError> {
        let out = &mut *self.out;
        if d > out.len() - self.start {
            return err("distance too far back");
        }
        let from = out.len() - d;
        if d >= len {
            out.extend_from_within(from..from + len);
        } else {
            for k in 0..len {
                let c = out[from + k];
                out.push(c);
            }
        }
        Ok(())
    }
}

struct Stream<'a> {
    /// The text not yet handed on, after at least the window's worth already handed on (or all
    /// of the member's text so far).
    buf: Vec<u8>,
    /// The member's bytes so far, and the CRC-32 of those handed on.
    member: u64,
    crc: u32,
    sink: &'a mut dyn FnMut(&[u8]) -> bool,
    stopped: bool,
}

impl Stream<'_> {
    fn emit(&mut self, text: &[u8]) {
        if !self.stopped && !text.is_empty() {
            self.crc = crc32_update(self.crc, text);
            self.stopped = !(self.sink)(text);
        }
    }

    /// Hands on all but the window once enough has gathered.
    #[inline]
    fn drain(&mut self) {
        if self.buf.len() >= STREAM_PIECE + HISTORY {
            let n = self.buf.len() - HISTORY;
            let text = std::mem::take(&mut self.buf);
            self.emit(&text[..n]);
            self.buf = text;
            self.buf.drain(..n);
        }
    }
}

impl Output for Stream<'_> {
    #[inline]
    fn push(&mut self, b: u8) {
        self.buf.push(b);
        self.member += 1;
        self.drain();
    }

    #[inline]
    fn copy(&mut self, d: usize, len: usize) -> Result<(), GzError> {
        // the buffer holds the window, or the whole member so far
        if d as u64 > self.member {
            return err("distance too far back");
        }
        let from = self.buf.len() - d;
        if d >= len {
            self.buf.extend_from_within(from..from + len);
        } else {
            for k in 0..len {
                let c = self.buf[from + k];
                self.buf.push(c);
            }
        }
        self.member += len as u64;
        self.drain();
        Ok(())
    }

    fn stopped(&self) -> bool {
        self.stopped
    }
}

/// Decodes the member at `pos`: returns the position after it, and its trailer's CRC-32 and
/// length, which the caller checks.
fn member<O: Output>(b: &[u8], mut pos: usize, out: &mut O) -> Result<(usize, u32, u32), GzError> {
    if b.len() < pos + 18 || !is_gzip(&b[pos..]) {
        return err("not a gzip member");
    }
    if b[pos + 2] != 8 {
        return err("compression method is not deflate");
    }
    let flags = b[pos + 3];
    pos += 10;
    if flags & 0x04 != 0 {
        // FEXTRA
        let xlen = u16::from_le_bytes([b[pos], b[pos + 1]]) as usize;
        pos += 2 + xlen;
    }
    for bit in [0x08u8, 0x10] {
        // FNAME, FCOMMENT: zero-terminated
        if flags & bit != 0 {
            while *b.get(pos).ok_or(GzError("truncated header".into()))? != 0 {
                pos += 1;
            }
            pos += 1;
        }
    }
    if flags & 0x02 != 0 {
        pos += 2; // FHCRC
    }
    let mut r = BitReader { b, pos, bit: 0, nbits: 0 };
    inflate(&mut r, out)?;
    let pos = r.byte_pos();
    let trailer = b.get(pos..pos + 8).ok_or(GzError("truncated trailer".into()))?;
    let crc = u32::from_le_bytes(trailer[..4].try_into().unwrap());
    let isize = u32::from_le_bytes(trailer[4..].try_into().unwrap());
    Ok((pos + 8, crc, isize))
}

struct BitReader<'a> {
    b: &'a [u8],
    pos: usize,
    bit: u64,
    nbits: u32,
}

impl BitReader<'_> {
    fn refill(&mut self) {
        while self.nbits <= 56 {
            let byte = if self.pos < self.b.len() { self.b[self.pos] } else { 0 };
            self.pos += 1;
            self.bit |= (byte as u64) << self.nbits;
            self.nbits += 8;
        }
    }

    fn bits(&mut self, n: u32) -> Result<u32, GzError> {
        if n == 0 {
            return Ok(0);
        }
        if self.nbits < n {
            self.refill();
        }
        if self.pos > self.b.len() + 8 {
            return err("unexpected end of data");
        }
        let v = (self.bit & ((1u64 << n) - 1)) as u32;
        self.bit >>= n;
        self.nbits -= n;
        Ok(v)
    }

    fn peek(&mut self, n: u32) -> u32 {
        if self.nbits < n {
            self.refill();
        }
        (self.bit & ((1u64 << n) - 1)) as u32
    }

    fn consume(&mut self, n: u32) {
        self.bit >>= n;
        self.nbits -= n;
    }

    /// Drops the bits up to the next byte boundary.
    fn align(&mut self) {
        let r = self.nbits % 8;
        self.consume(r);
    }

    /// The position of the next unread byte (after `align`).
    fn byte_pos(&self) -> usize {
        self.pos - (self.nbits / 8) as usize
    }
}

const FAST_BITS: u32 = 10;

/// A canonical Huffman code: counts per length, symbols in code order, and a lookup table for
/// codes of up to `FAST_BITS` bits (entry: symbol << 4 | length, or 0 when longer).
struct Huffman {
    count: [u16; 16],
    symbol: Vec<u16>,
    fast: Vec<u16>,
}

impl Huffman {
    #[allow(clippy::needless_range_loop)]
    fn new(lengths: &[u8]) -> Result<Huffman, GzError> {
        let mut count = [0u16; 16];
        for &l in lengths {
            count[l as usize] += 1;
        }
        count[0] = 0;
        let mut offs = [0u16; 16];
        for len in 1..16 {
            offs[len] = offs[len - 1] + count[len - 1];
        }
        let mut symbol = vec![0u16; lengths.len()];
        for (s, &l) in lengths.iter().enumerate() {
            if l != 0 {
                symbol[offs[l as usize] as usize] = s as u16;
                offs[l as usize] += 1;
            }
        }
        // the fast table: walk codes in canonical order
        let mut fast = vec![0u16; 1 << FAST_BITS];
        let (mut first, mut index) = (0u32, 0usize);
        for len in 1..=FAST_BITS as usize {
            let c = count[len] as u32;
            for k in 0..c {
                let codeval = first + k; // canonical code, MSB-first
                let sym = symbol[index + k as usize];
                // DEFLATE sends codes MSB-first within the LSB-first bit stream: reverse
                let mut rev = 0u32;
                for b in 0..len {
                    rev |= ((codeval >> b) & 1) << (len - 1 - b);
                }
                let step = 1u32 << len;
                let mut f = rev;
                while f < (1 << FAST_BITS) {
                    fast[f as usize] = (sym << 4) | len as u16;
                    f += step;
                }
            }
            index += c as usize;
            first = (first + c) << 1;
        }
        Ok(Huffman { count, symbol, fast })
    }

    fn decode(&self, r: &mut BitReader) -> Result<u16, GzError> {
        let e = self.fast[r.peek(FAST_BITS) as usize];
        if e != 0 {
            r.consume((e & 15) as u32);
            return Ok(e >> 4);
        }
        // canonical decode, bit by bit (puff.c's method)
        let (mut code, mut first, mut index) = (0i32, 0i32, 0i32);
        for len in 1..16 {
            code |= r.bits(1)? as i32;
            let count = self.count[len] as i32;
            if code - count < first {
                return Ok(self.symbol[(index + (code - first)) as usize]);
            }
            index += count;
            first += count;
            first <<= 1;
            code <<= 1;
        }
        err("invalid Huffman code")
    }
}

const LBASE: [u16; 29] = [3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258];
const LEXT: [u8; 29] = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0];
const DBASE: [u16; 30] = [1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577];
const DEXT: [u8; 30] = [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13];

fn inflate<O: Output>(r: &mut BitReader, out: &mut O) -> Result<(), GzError> {
    loop {
        if out.stopped() {
            return err("stopped");
        }
        let last = r.bits(1)?;
        match r.bits(2)? {
            0 => {
                r.align();
                let len = r.bits(16)?;
                let nlen = r.bits(16)?;
                if len != !nlen & 0xffff {
                    return err("stored block length check failed");
                }
                for _ in 0..len {
                    out.push(r.bits(8)? as u8);
                }
            }
            1 => {
                let mut l = [0u8; 288];
                l[..144].fill(8);
                l[144..256].fill(9);
                l[256..280].fill(7);
                l[280..].fill(8);
                let lit = Huffman::new(&l)?;
                let dist = Huffman::new(&[5u8; 30])?;
                codes(r, out, &lit, &dist)?;
            }
            2 => {
                let nlen = r.bits(5)? as usize + 257;
                let ndist = r.bits(5)? as usize + 1;
                let ncode = r.bits(4)? as usize + 4;
                const ORDER: [usize; 19] = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15];
                let mut cl = [0u8; 19];
                for &o in ORDER.iter().take(ncode) {
                    cl[o] = r.bits(3)? as u8;
                }
                let clh = Huffman::new(&cl)?;
                let mut lengths = vec![0u8; nlen + ndist];
                let mut i = 0;
                while i < nlen + ndist {
                    let sym = clh.decode(r)?;
                    match sym {
                        0..=15 => {
                            lengths[i] = sym as u8;
                            i += 1;
                        }
                        16 => {
                            if i == 0 {
                                return err("repeat with no previous length");
                            }
                            let prev = lengths[i - 1];
                            for _ in 0..3 + r.bits(2)? {
                                *lengths.get_mut(i).ok_or(GzError("too many lengths".into()))? = prev;
                                i += 1;
                            }
                        }
                        17 | 18 => {
                            let n = if sym == 17 { 3 + r.bits(3)? } else { 11 + r.bits(7)? };
                            for _ in 0..n {
                                *lengths.get_mut(i).ok_or(GzError("too many lengths".into()))? = 0;
                                i += 1;
                            }
                        }
                        _ => return err("bad code length symbol"),
                    }
                }
                let lit = Huffman::new(&lengths[..nlen])?;
                let dist = Huffman::new(&lengths[nlen..])?;
                codes(r, out, &lit, &dist)?;
            }
            _ => return err("invalid block type"),
        }
        if last == 1 {
            r.align();
            return Ok(());
        }
    }
}

fn codes<O: Output>(r: &mut BitReader, out: &mut O, lit: &Huffman, dist: &Huffman) -> Result<(), GzError> {
    loop {
        let sym = lit.decode(r)? as usize;
        if sym < 256 {
            out.push(sym as u8);
        } else if sym == 256 {
            return Ok(());
        } else {
            let s = sym - 257;
            if s >= 29 {
                return err("bad length symbol");
            }
            let len = LBASE[s] as usize + r.bits(LEXT[s] as u32)? as usize;
            let ds = dist.decode(r)? as usize;
            if ds >= 30 {
                return err("bad distance symbol");
            }
            let d = DBASE[ds] as usize + r.bits(DEXT[ds] as u32)? as usize;
            out.copy(d, len)?;
        }
        if out.stopped() {
            return err("stopped");
        }
    }
}

/// CRC-32 (IEEE 802.3, reflected, as gzip uses it).
pub fn crc32(data: &[u8]) -> u32 {
    crc32_update(0, data)
}

/// The CRC-32 of `A` followed by `data`, from `crc32(A)`.
pub fn crc32_update(crc: u32, data: &[u8]) -> u32 {
    // slicing by 8 (Intel's): table k advances a byte's CRC through k further zero bytes, so
    // eight bytes are folded in at once; the result is the bytewise loop's
    static TABLES: std::sync::OnceLock<[[u32; 256]; 8]> = std::sync::OnceLock::new();
    let t = TABLES.get_or_init(|| {
        let mut t = [[0u32; 256]; 8];
        for i in 0..256 {
            let mut c = i as u32;
            for _ in 0..8 {
                c = if c & 1 != 0 { 0xedb8_8320 ^ (c >> 1) } else { c >> 1 };
            }
            t[0][i] = c;
        }
        for k in 1..8 {
            for i in 0..256 {
                let c = t[k - 1][i];
                t[k][i] = (c >> 8) ^ t[0][(c & 0xff) as usize];
            }
        }
        t
    });
    let mut c = !crc;
    let mut eights = data.chunks_exact(8);
    for b in &mut eights {
        let lo = u32::from_le_bytes([b[0], b[1], b[2], b[3]]) ^ c;
        let hi = u32::from_le_bytes([b[4], b[5], b[6], b[7]]);
        c = t[7][(lo & 0xff) as usize]
            ^ t[6][((lo >> 8) & 0xff) as usize]
            ^ t[5][((lo >> 16) & 0xff) as usize]
            ^ t[4][(lo >> 24) as usize]
            ^ t[3][(hi & 0xff) as usize]
            ^ t[2][((hi >> 8) & 0xff) as usize]
            ^ t[1][((hi >> 16) & 0xff) as usize]
            ^ t[0][(hi >> 24) as usize];
    }
    for &b in eights.remainder() {
        c = t[0][((c ^ b as u32) & 0xff) as usize] ^ (c >> 8);
    }
    !c
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crc_of_known_text() {
        assert_eq!(crc32(b"123456789"), 0xcbf4_3926);
        // against the bytewise definition, at every length and alignment of the remainder
        let data: Vec<u8> = (0..1000u32).map(|i| (i.wrapping_mul(2_654_435_761) >> 13) as u8).collect();
        for len in [0, 1, 7, 8, 9, 15, 16, 17, 100, 999, 1000] {
            let mut c = !0u32;
            for &b in &data[..len] {
                c ^= b as u32;
                for _ in 0..8 {
                    c = if c & 1 != 0 { 0xedb8_8320 ^ (c >> 1) } else { c >> 1 };
                }
            }
            assert_eq!(crc32(&data[..len]), !c, "{len} bytes");
        }
    }

    /// Decompresses gzip files of the committed fixtures and compares with the system's gzip.
    #[test]
    fn matches_system_gzip() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/doubletfinder");
        let mut checked = 0;
        for obj in ["soupx_tenx_test", "cellbender_fromraw_test"] {
            for f in ["matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz"] {
                let path = root.join(obj).join("input").join(f);
                let Ok(bytes) = std::fs::read(&path) else { continue };
                let got = gunzip(&bytes).unwrap();
                let Ok(sys) = std::process::Command::new("gzip").arg("-dc").arg(&path).output() else {
                    continue;
                };
                assert!(sys.status.success());
                assert_eq!(got, sys.stdout, "{}", path.display());
                checked += 1;
            }
        }
        assert!(checked > 0 || std::process::Command::new("gzip").arg("--version").output().is_err());
    }

    /// A stream decodes what [`gunzip`] does, in pieces of at most about [`STREAM_PIECE`] bytes:
    /// across several pieces (with matches reaching back over a hand-over), across members, and
    /// stopping early when asked; a damaged CRC is caught.
    #[test]
    fn streams_what_gunzip_decodes() {
        // text with repeats near and far, longer than two pieces
        let mut text = Vec::with_capacity(STREAM_PIECE * 2 + 300_000);
        let mut x = 0x2545_f491u32;
        while text.len() < STREAM_PIECE * 2 + 300_000 {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            text.extend_from_slice(format!("{} {} {}\n", x % 5000, x % 97, x % 7).as_bytes());
        }
        let one = crate::deflate::gzip(&text);
        let mut two = one.clone();
        two.extend_from_slice(&crate::deflate::gzip(b"second member\n"));
        for (z, want) in [(&one, text.clone()), (&two, [&text[..], b"second member\n"].concat())] {
            let mut got = Vec::new();
            let mut pieces = 0;
            gunzip_stream(z, &mut |t| {
                assert!(t.len() <= STREAM_PIECE + HISTORY + MAX_COPY);
                got.extend_from_slice(t);
                pieces += 1;
                true
            })
            .unwrap();
            assert!(pieces >= 3, "{pieces} pieces");
            assert_eq!(got, want);
            assert_eq!(gunzip(z).unwrap(), want);
        }
        // stopping after the first piece
        let mut first = 0;
        let mut calls = 0;
        gunzip_stream(&one, &mut |t| {
            first = t.len();
            calls += 1;
            false
        })
        .unwrap();
        assert!(calls == 1 && (STREAM_PIECE..STREAM_PIECE + MAX_COPY).contains(&first), "{calls} calls, {first} bytes");
        // a damaged trailer
        let mut bad = one.clone();
        let n = bad.len();
        bad[n - 8] ^= 1;
        assert!(gunzip_stream(&bad, &mut |_| true).is_err());
        assert!(gunzip(&bad).is_err());
    }

}
