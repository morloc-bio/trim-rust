// Rust implementations of trim.

#[allow(non_snake_case)]
#[derive(Clone, Debug)]
pub struct BioTrimOpts {
    pub adapter: String,
    pub adapter2: String,
    pub errorRate: f64,
    pub minOverlap: i64,
    pub quality: i64,
    pub minLength: i64,
}

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct BioTrimStats {
    pub pairs: i64,
    pub kept: i64,
    pub basesIn: (i64, i64),
    pub qualityBases: (i64, i64),
    pub adapterBases: (i64, i64),
    pub basesOut: (i64, i64),
    pub adapterReads: (i64, i64),
    pub adapterLengths: (Vec<i64>, Vec<i64>),
    pub lengths: Vec<i64>,
}

#[derive(Clone, Debug)]
pub struct BioTrimmedReads {
    pub reads: Vec<BioFastqEntry>,
    pub index: Vec<u32>,
    pub stats: BioTrimStats,
}

#[derive(Clone, Debug)]
pub struct BioTrimmed {
    pub pairs: Vec<(BioFastqEntry, BioFastqEntry)>,
    pub index: Vec<u32>,
    pub stats: BioTrimStats,
}

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct BioAdapterCounts {
    pub illumina: i64,
    pub nextera: i64,
    pub smallRna: i64,
    pub reads: i64,
}

// Mates longer than this are counted in the last length bin.
const BIOTRIM_MAX_LEN: usize = 1000;

fn biotrim_check(o: &BioTrimOpts) {
    if !(o.errorRate >= 0.0 && o.errorRate < 1.0) {
        panic!("trim: errorRate must lie in [0, 1)");
    }
    if o.minOverlap < 1 {
        panic!("trim: minOverlap must be at least 1");
    }
    if o.adapter.is_empty() || o.adapter2.is_empty() {
        panic!("trim: adapters must not be empty");
    }
}

// The length to keep after quality trimming the 3' end (cutadapt's rule):
// the cut that maximizes the sum of (cutoff - q) over the removed tail,
// scanning from the end until the sum goes negative.
fn biotrim_quality_cut(quals: &[u8], cutoff: i64) -> usize {
    if cutoff <= 0 {
        return quals.len();
    }
    let (mut s, mut best) = (0i64, 0i64);
    let mut cut = quals.len();
    for i in (0..quals.len()).rev() {
        s += cutoff - (quals[i] as i64 - 33);
        if s < 0 {
            break;
        }
        if s > best {
            best = s;
            cut = i;
        }
    }
    cut
}

// Errors allowed in `len` aligned adapter bases, at a rate given in parts
// per million.
fn biotrim_allowed(rate_ppm: u64, len: usize) -> usize {
    (len as u64 * rate_ppm / 1_000_000) as usize
}

// One mate's adapter and matching rules, prepared once per batch. `peq` is
// the match mask of Myers' algorithm per byte (either case), used when
// `bitpar` (adapters of 1 to 64 bases), with the adapter's last base at bit
// 63 and `mask` covering its bits.
struct BiotrimAdapter {
    seq: Vec<u8>,
    peq: [u64; 256],
    mask: u64,
    bitpar: bool,
    rate_ppm: u64,
    min_overlap: usize,
}

impl BiotrimAdapter {
    fn new(adapter: &str, o: &BioTrimOpts) -> BiotrimAdapter {
        let seq = adapter.to_ascii_uppercase().into_bytes();
        let m = seq.len();
        let bitpar = m >= 1 && m <= 64;
        let mut peq = [0u64; 256];
        let mut mask = 0;
        if bitpar {
            mask = !0u64 << (64 - m);
            for (i, &c) in seq.iter().enumerate() {
                let bit = 1u64 << (64 - m + i);
                peq[c as usize] |= bit;
                peq[c.to_ascii_lowercase() as usize] |= bit;
            }
        }
        BiotrimAdapter { seq, peq, mask, bitpar, rate_ppm: (o.errorRate * 1_000_000.0).round() as u64, min_overlap: o.minOverlap.max(1) as usize }
    }
}

// Where the adapter can match a read: the first read column at which the
// whole adapter ends within its budget, and the longest adapter prefix
// within its budget at the read's end; each with its edit distance.
#[derive(Clone, Copy, Default)]
struct BiotrimScan {
    full: Option<(usize, usize)>,
    partial: Option<(usize, usize)>,
}

// Myers' bit-vector state after some columns of a read: the vertical
// deltas, the last row's distance, and the first full match seen.
#[derive(Clone, Copy)]
struct BiotrimState {
    pv: u64,
    mv: u64,
    score: u64,
    full: Option<(usize, usize)>,
}

impl BiotrimState {
    fn new(a: &BiotrimAdapter) -> BiotrimState {
        BiotrimState { pv: a.mask, mv: 0, score: a.seq.len() as u64, full: None }
    }
}

// Myers' bit-vector edit distance of the adapter against read columns
// `from..`, with free leading read bases; then the partial match from the
// last column's vertical deltas.
fn biotrim_scan_from(a: &BiotrimAdapter, b: &[u8], from: usize, mut st: BiotrimState) -> BiotrimScan {
    let m = a.seq.len();
    let mask = a.mask;
    let budget1 = biotrim_allowed(a.rate_ppm, m) as u64 + 1;
    let (mut pv, mut mv, mut score) = (st.pv, st.mv, st.score);
    for (j, &c) in b.iter().enumerate().skip(from) {
        let eq = a.peq[c as usize];
        let xv = eq | mv;
        let xh = (((eq & pv).wrapping_add(pv)) ^ pv) | eq;
        let ph = (mv | !(xh | pv)) & mask;
        let mh = pv & xh;
        score = score.wrapping_add(ph >> 63).wrapping_sub(mh >> 63);
        if score < budget1 && st.full.is_none() {
            st.full = Some((j + 1, score as usize));
        }
        let ph = ph << 1;
        let mh = mh << 1;
        pv = (mh | !(xv | ph)) & mask;
        mv = ph & xv;
    }
    let mut partial = None;
    let mut d: i64 = 0;
    for i in 1..=m.min(b.len()) {
        let bit = 64 - m + i - 1;
        d += ((pv >> bit) & 1) as i64 - ((mv >> bit) & 1) as i64;
        if i >= a.min_overlap && d <= biotrim_allowed(a.rate_ppm, i) as i64 {
            partial = Some((i, d as usize));
        }
    }
    BiotrimScan { full: st.full, partial }
}

// The scan of four reads at once, one per 64-bit lane, in lockstep over the
// shortest read's columns; each read's remaining columns are scanned alone.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn biotrim_scan4_avx2(ads: [&BiotrimAdapter; 4], reads: [&[u8]; 4]) -> [BiotrimScan; 4] {
    use std::arch::x86_64::*;
    let n = reads.iter().map(|r| r.len()).min().unwrap_or(0);
    let b1 = |l: usize| (biotrim_allowed(ads[l].rate_ppm, ads[l].seq.len()) + 1) as i64;
    let len = |l: usize| ads[l].seq.len() as i64;
    let mask = _mm256_setr_epi64x(ads[0].mask as i64, ads[1].mask as i64, ads[2].mask as i64, ads[3].mask as i64);
    let budget1 = _mm256_setr_epi64x(b1(0), b1(1), b1(2), b1(3));
    let ones = _mm256_set1_epi64x(-1);
    let mut pv = mask;
    let mut mv = _mm256_setzero_si256();
    let mut score = _mm256_setr_epi64x(len(0), len(1), len(2), len(3));
    let (r0, r1, r2, r3) = (&reads[0][..n], &reads[1][..n], &reads[2][..n], &reads[3][..n]);
    let (t0, t1, t2, t3) = (&ads[0].peq, &ads[1].peq, &ads[2].peq, &ads[3].peq);
    let mut full: [Option<(usize, usize)>; 4] = [None; 4];
    let mut done = 0i32;
    for j in 0..n {
        let eq = _mm256_setr_epi64x(t0[r0[j] as usize] as i64, t1[r1[j] as usize] as i64, t2[r2[j] as usize] as i64, t3[r3[j] as usize] as i64);
        let xv = _mm256_or_si256(eq, mv);
        let xh = _mm256_or_si256(_mm256_xor_si256(_mm256_add_epi64(_mm256_and_si256(eq, pv), pv), pv), eq);
        let ph = _mm256_and_si256(_mm256_or_si256(mv, _mm256_andnot_si256(_mm256_or_si256(xh, pv), ones)), mask);
        let mh = _mm256_and_si256(pv, xh);
        score = _mm256_sub_epi64(_mm256_add_epi64(score, _mm256_srli_epi64::<63>(ph)), _mm256_srli_epi64::<63>(mh));
        // lanes whose last row is within budget: score - (budget + 1) < 0
        let hit = _mm256_movemask_pd(_mm256_castsi256_pd(_mm256_sub_epi64(score, budget1))) & !done;
        if hit != 0 {
            let mut sc = [0u64; 4];
            // SAFETY: `sc` holds four u64s, the size of a __m256i.
            unsafe { _mm256_storeu_si256(sc.as_mut_ptr() as *mut __m256i, score) };
            for l in 0..4 {
                if hit & (1 << l) != 0 {
                    full[l] = Some((j + 1, sc[l] as usize));
                }
            }
            done |= hit;
        }
        let ph = _mm256_slli_epi64::<1>(ph);
        let mh = _mm256_slli_epi64::<1>(mh);
        pv = _mm256_and_si256(_mm256_or_si256(mh, _mm256_andnot_si256(_mm256_or_si256(xv, ph), ones)), mask);
        mv = _mm256_and_si256(ph, xv);
    }
    let (mut p, mut q, mut sc) = ([0u64; 4], [0u64; 4], [0u64; 4]);
    // SAFETY: each destination holds four u64s, the size of a __m256i.
    unsafe {
        _mm256_storeu_si256(p.as_mut_ptr() as *mut __m256i, pv);
        _mm256_storeu_si256(q.as_mut_ptr() as *mut __m256i, mv);
        _mm256_storeu_si256(sc.as_mut_ptr() as *mut __m256i, score);
    }
    std::array::from_fn(|l| biotrim_scan_from(ads[l], reads[l], n, BiotrimState { pv: p[l], mv: q[l], score: sc[l], full: full[l] }))
}

// The alignment of adapter[..rows] against read columns after `from`, with
// free leading read bases from `from` on. Returns the last column's (cost,
// start) per row, and the start of the leftmost column whose last row costs
// at most `budget`, if any. An alignment's start follows its path back
// preferring a match or mismatch, then a deletion, then an insertion.
fn biotrim_align(adapter: &[u8], rows: usize, b: &[u8], from: usize, budget: usize) -> (Vec<usize>, Vec<usize>, Option<usize>) {
    let mut cost: Vec<usize> = (0..=rows).collect();
    let mut start: Vec<usize> = vec![from; rows + 1];
    let mut first: Option<usize> = None;
    for j in from + 1..=b.len() {
        let c = b[j - 1].to_ascii_uppercase();
        let (mut diag_cost, mut diag_start) = (cost[0], start[0]);
        cost[0] = 0;
        start[0] = j;
        for i in 1..=rows {
            let (left_cost, left_start) = (cost[i], start[i]);
            let mut best = (diag_cost + (adapter[i - 1] != c) as usize, diag_start);
            if cost[i - 1] + 1 < best.0 {
                best = (cost[i - 1] + 1, start[i - 1]);
            }
            if left_cost + 1 < best.0 {
                best = (left_cost + 1, left_start);
            }
            cost[i] = best.0;
            start[i] = best.1;
            diag_cost = left_cost;
            diag_start = left_start;
        }
        if first.is_none() && cost[rows] <= budget {
            first = Some(start[rows]);
        }
    }
    (cost, start, first)
}

// Where a 3' adapter starts in the first `n` bases of a read (`n` when it is
// absent), by cutadapt's rule: a semi-global alignment with unit costs
// (mismatch, insertion, deletion), free leading read bases. A full match is
// the leftmost alignment of the whole adapter within its error budget; a
// partial match is the longest adapter prefix (at least `min_overlap`)
// aligned to the end of the read within its budget; the earlier start wins.
// Bases compare ignoring case.
//
// An alignment of i adapter bases ending at read column j at distance k
// starts at or after j - i - k (each unaligned base costs one), so the
// alignment over those columns alone, with free leading bases from there,
// gives the same start: every cell on the chosen path keeps its cost, and no
// cell left of it can tie with it. The scan finds j, i and k.
fn biotrim_start_from_scan(a: &BiotrimAdapter, b: &[u8], hits: &BiotrimScan) -> usize {
    let (n, m) = (b.len(), a.seq.len());
    let full = hits.full.map(|(j, k)| {
        let (_, _, first) = biotrim_align(&a.seq, m, &b[..j], j.saturating_sub(m + k), biotrim_allowed(a.rate_ppm, m));
        first.expect("the scan's full match is in its band")
    });
    let partial = hits.partial.map(|(i, k)| {
        let (cost, start, _) = biotrim_align(&a.seq, i, b, n.saturating_sub(i + k), 0);
        debug_assert_eq!(cost[i], k);
        start[i]
    });
    full.into_iter().chain(partial).min().unwrap_or(n)
}

// The same by the full alignment, for adapters the scan does not take.
fn biotrim_start_by_alignment(a: &BiotrimAdapter, b: &[u8]) -> usize {
    let (n, m) = (b.len(), a.seq.len());
    if n == 0 || m == 0 {
        return n;
    }
    let (cost, start, full) = biotrim_align(&a.seq, m, b, 0, biotrim_allowed(a.rate_ppm, m));
    let partial = (a.min_overlap..=m.min(n)).rev().find(|&i| cost[i] <= biotrim_allowed(a.rate_ppm, i)).map(|i| start[i]);
    full.into_iter().chain(partial).min().unwrap_or(n)
}

// Where the adapter starts in each read (each read already cut to the bases
// considered). Reads of similar length are scanned together.
fn biotrim_adapter_starts(mates: &[(&BiotrimAdapter, &[u8])]) -> Vec<usize> {
    let mut out = vec![0usize; mates.len()];
    let mut scan: Vec<usize> = Vec::with_capacity(mates.len());
    for (x, &(a, b)) in mates.iter().enumerate() {
        if a.bitpar && !b.is_empty() {
            scan.push(x);
        } else {
            out[x] = biotrim_start_by_alignment(a, b);
        }
    }
    let mut rest: &[usize] = &scan;
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") {
            scan.sort_by_key(|&x| mates[x].1.len());
            let groups = scan.chunks_exact(4);
            rest = groups.remainder();
            for g in groups {
                // SAFETY: the CPU has AVX2.
                let hits = unsafe { biotrim_scan4_avx2([mates[g[0]].0, mates[g[1]].0, mates[g[2]].0, mates[g[3]].0], [mates[g[0]].1, mates[g[1]].1, mates[g[2]].1, mates[g[3]].1]) };
                for (k, &x) in g.iter().enumerate() {
                    out[x] = biotrim_start_from_scan(mates[x].0, mates[x].1, &hits[k]);
                }
            }
        }
    }
    for &x in rest {
        let (a, b) = mates[x];
        out[x] = biotrim_start_from_scan(a, b, &biotrim_scan_from(a, b, 0, BiotrimState::new(a)));
    }
    out
}

fn biotrim_prefix(e: &BioFastqEntry, n: usize) -> BioFastqEntry {
    BioSequence {
        header: e.header.clone(),
        bases: BioBaseQual { bases: e.bases.bases[..n].to_vec(), quals: e.bases.quals[..n].to_vec() },
    }
}

fn biotrim_count(v: &mut Vec<i64>, n: usize) {
    let i = n.min(BIOTRIM_MAX_LEN);
    if v.len() <= i {
        v.resize(i + 1, 0);
    }
    v[i] += 1;
}

fn biotrim_add_vec(a: &[i64], b: &[i64]) -> Vec<i64> {
    let mut out = vec![0i64; a.len().max(b.len())];
    for (i, x) in a.iter().enumerate() {
        out[i] += x;
    }
    for (i, x) in b.iter().enumerate() {
        out[i] += x;
    }
    out
}

// Trim one chunk; with `keep` false only the statistics are made.
fn biotrim_chunk(o: &BioTrimOpts, xs: &[(BioFastqEntry, BioFastqEntry)], keep: bool) -> (Vec<(BioFastqEntry, BioFastqEntry)>, Vec<u32>, BioTrimStats) {
    let a1 = BiotrimAdapter::new(&o.adapter, o);
    let a2 = BiotrimAdapter::new(&o.adapter2, o);
    let min = o.minLength.max(0) as usize;
    let mut out = Vec::with_capacity(if keep { xs.len() } else { 0 });
    let mut index = Vec::with_capacity(if keep { xs.len() } else { 0 });
    let mut st = BioTrimStats::default();
    let mut mates: Vec<(&BiotrimAdapter, &[u8])> = Vec::with_capacity(2 * xs.len());
    for (r1, r2) in xs {
        for (a, r) in [(&a1, r1), (&a2, r2)] {
            if r.bases.quals.len() != r.bases.bases.len() {
                panic!("trim: '{}': quality length differs from sequence length", r1.header);
            }
            mates.push((a, &r.bases.bases[..biotrim_quality_cut(&r.bases.quals, o.quality)]));
        }
    }
    let starts = biotrim_adapter_starts(&mates);
    for (i, (r1, r2)) in xs.iter().enumerate() {
        let (l1, l2) = (r1.bases.bases.len(), r2.bases.bases.len());
        let (q1, k1) = (mates[2 * i].1.len(), starts[2 * i]);
        let (q2, k2) = (mates[2 * i + 1].1.len(), starts[2 * i + 1]);
        st.pairs += 1;
        st.basesIn.0 += l1 as i64;
        st.basesIn.1 += l2 as i64;
        st.qualityBases.0 += (l1 - q1) as i64;
        st.qualityBases.1 += (l2 - q2) as i64;
        st.adapterBases.0 += (q1 - k1) as i64;
        st.adapterBases.1 += (q2 - k2) as i64;
        if k1 < q1 {
            st.adapterReads.0 += 1;
            biotrim_count(&mut st.adapterLengths.0, q1 - k1);
        }
        if k2 < q2 {
            st.adapterReads.1 += 1;
            biotrim_count(&mut st.adapterLengths.1, q2 - k2);
        }
        if k1 >= min && k2 >= min {
            st.kept += 1;
            st.basesOut.0 += k1 as i64;
            st.basesOut.1 += k2 as i64;
            biotrim_count(&mut st.lengths, k1);
            biotrim_count(&mut st.lengths, k2);
            if keep {
                out.push((biotrim_prefix(r1, k1), biotrim_prefix(r2, k2)));
                index.push(i as u32);
            }
        }
    }
    (out, index, st)
}

// Trim one chunk of single-end reads; the statistics count them as first
// mates of pairs with an empty second mate.
fn biotrim_chunk_single(o: &BioTrimOpts, xs: &[BioFastqEntry]) -> (Vec<BioFastqEntry>, Vec<u32>, BioTrimStats) {
    let a1 = BiotrimAdapter::new(&o.adapter, o);
    let min = o.minLength.max(0) as usize;
    let mut out = Vec::with_capacity(xs.len());
    let mut index = Vec::with_capacity(xs.len());
    let mut st = BioTrimStats::default();
    let mut mates: Vec<(&BiotrimAdapter, &[u8])> = Vec::with_capacity(xs.len());
    for r in xs {
        if r.bases.quals.len() != r.bases.bases.len() {
            panic!("trim: '{}': quality length differs from sequence length", r.header);
        }
        mates.push((&a1, &r.bases.bases[..biotrim_quality_cut(&r.bases.quals, o.quality)]));
    }
    let starts = biotrim_adapter_starts(&mates);
    for (i, r) in xs.iter().enumerate() {
        let l = r.bases.bases.len();
        let (q, k) = (mates[i].1.len(), starts[i]);
        st.pairs += 1;
        st.basesIn.0 += l as i64;
        st.qualityBases.0 += (l - q) as i64;
        st.adapterBases.0 += (q - k) as i64;
        if k < q {
            st.adapterReads.0 += 1;
            biotrim_count(&mut st.adapterLengths.0, q - k);
        }
        if k >= min {
            st.kept += 1;
            st.basesOut.0 += k as i64;
            biotrim_count(&mut st.lengths, k);
            out.push(biotrim_prefix(r, k));
            index.push(i as u32);
        }
    }
    (out, index, st)
}

pub fn biotrim_trim_reads(o: &BioTrimOpts, xs: &Vec<BioFastqEntry>) -> BioTrimmedReads {
    biotrim_check(o);
    let (reads, index, stats) = biotrim_chunk_single(o, xs);
    BioTrimmedReads { reads, index, stats }
}

pub fn biotrim_merge_stats(a: &BioTrimStats, b: &BioTrimStats) -> BioTrimStats {
    let add = |x: (i64, i64), y: (i64, i64)| (x.0 + y.0, x.1 + y.1);
    BioTrimStats {
        pairs: a.pairs + b.pairs,
        kept: a.kept + b.kept,
        basesIn: add(a.basesIn, b.basesIn),
        qualityBases: add(a.qualityBases, b.qualityBases),
        adapterBases: add(a.adapterBases, b.adapterBases),
        basesOut: add(a.basesOut, b.basesOut),
        adapterReads: add(a.adapterReads, b.adapterReads),
        adapterLengths: (
            biotrim_add_vec(&a.adapterLengths.0, &b.adapterLengths.0),
            biotrim_add_vec(&a.adapterLengths.1, &b.adapterLengths.1),
        ),
        lengths: biotrim_add_vec(&a.lengths, &b.lengths),
    }
}

pub fn biotrim_trim_pairs(o: &BioTrimOpts, xs: &Vec<(BioFastqEntry, BioFastqEntry)>) -> BioTrimmed {
    biotrim_check(o);
    let (pairs, index, stats) = biotrim_chunk(o, xs, true);
    BioTrimmed { pairs, index, stats }
}

pub fn biotrim_trim_stats(o: &BioTrimOpts, xs: &Vec<(BioFastqEntry, BioFastqEntry)>) -> BioTrimStats {
    biotrim_check(o);
    biotrim_chunk(o, xs, false).2
}

pub fn biotrim_trim_pair(o: &BioTrimOpts, x: &(BioFastqEntry, BioFastqEntry)) -> Vec<(BioFastqEntry, BioFastqEntry)> {
    biotrim_check(o);
    biotrim_chunk(o, std::slice::from_ref(x), true).0
}

fn biotrim_contains(hay: &[u8], needle: &[u8]) -> bool {
    hay.windows(needle.len()).any(|w| w == needle)
}

fn biotrim_count_adapters<'a, I: Iterator<Item = &'a BioFastqEntry>>(xs: I) -> BioAdapterCounts {
    let mut c = BioAdapterCounts::default();
    for r in xs {
        let b = &r.bases.bases;
        c.reads += 1;
        c.illumina += biotrim_contains(b, b"AGATCGGAAGAGC") as i64;
        c.nextera += biotrim_contains(b, b"CTGTCTCTTATA") as i64;
        c.smallRna += biotrim_contains(b, b"TGGAATTCTCGG") as i64;
    }
    c
}

pub fn biotrim_adapter_counts(xs: &Vec<(BioFastqEntry, BioFastqEntry)>) -> BioAdapterCounts {
    biotrim_count_adapters(xs.iter().map(|x| &x.0))
}

pub fn biotrim_adapter_counts_reads(xs: &Vec<BioFastqEntry>) -> BioAdapterCounts {
    biotrim_count_adapters(xs.iter())
}

pub fn biotrim_merge_adapter_counts(a: &BioAdapterCounts, b: &BioAdapterCounts) -> BioAdapterCounts {
    BioAdapterCounts {
        illumina: a.illumina + b.illumina,
        nextera: a.nextera + b.nextera,
        smallRna: a.smallRna + b.smallRna,
        reads: a.reads + b.reads,
    }
}

// Trim Galore 2.3.0's choice: the most counted, ties to the earlier of
// Illumina, Nextera, small RNA. The small RNA preset has its own second-mate
// adapter.
pub fn biotrim_with_detected_adapter(c: &BioAdapterCounts, o: &BioTrimOpts) -> BioTrimOpts {
    let (a, a2) = if c.nextera > c.illumina && c.nextera >= c.smallRna {
        ("CTGTCTCTTATA", "CTGTCTCTTATA")
    } else if c.smallRna > c.illumina && c.smallRna > c.nextera {
        ("TGGAATTCTCGG", "GATCGTCGGACT")
    } else {
        ("AGATCGGAAGAGC", "AGATCGGAAGAGC")
    };
    BioTrimOpts { adapter: a.to_string(), adapter2: a2.to_string(), ..o.clone() }
}

// Trim Galore 2.x JSON report
// ---------------------------

fn biotrim_json_str(s: &str) -> String {
    let mut out = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn biotrim_adapter_name(seq: &str) -> &'static str {
    match seq.to_ascii_uppercase().as_str() {
        "AGATCGGAAGAGC" => "Illumina",
        "CTGTCTCTTATA" => "Nextera",
        "TGGAATTCTCGG" => "smallRNA",
        _ => "Custom",
    }
}

pub fn biotrim_trim_galore_json(name1: &String, name2: &String, mate: i64, o: &BioTrimOpts, st: &BioTrimStats) -> String {
    if mate != 1 && mate != 2 {
        panic!("trimGaloreJson: mate must be 1 or 2, not {}", mate);
    }
    biotrim_json_report(&[name1, name2], mate, o, st)
}

pub fn biotrim_trim_galore_json_single(name: &String, o: &BioTrimOpts, st: &BioTrimStats) -> String {
    biotrim_json_report(&[name], 1, o, st)
}

// The report for one mate of pairs read from two files, or for single-end
// reads read from one.
fn biotrim_json_report(names: &[&String], mate: i64, o: &BioTrimOpts, st: &BioTrimStats) -> String {
    use std::fmt::Write;
    let paired = names.len() == 2;
    let pick = |x: (i64, i64)| if mate == 1 { x.0 } else { x.1 };
    let (adapter, hist) = if mate == 1 { (&o.adapter, &st.adapterLengths.0) } else { (&o.adapter2, &st.adapterLengths.1) };
    let adapter = adapter.to_ascii_uppercase();
    let dist: Vec<String> = hist.iter().enumerate().filter(|(_, &c)| c > 0).map(|(i, c)| format!("\"{}\": {}", i, c)).collect();
    let mut s = String::new();
    let _ = write!(
        s,
        "{{\n  \"tool\": \"Trim Galore\",\n  \"schema_version\": 1,\n  \"trim_galore_version\": \"biotrim\",\n  \"input_filenames\": [{}],\n  \"mode\": \"{}\",\n  \"read_number\": {},\n  \"command_line\": \"\",\n",
        names.iter().map(|n| biotrim_json_str(n)).collect::<Vec<_>>().join(", "),
        if paired { "paired-end" } else { "single-end" },
        mate
    );
    let _ = write!(
        s,
        "  \"parameters\": {{\n    \"quality_cutoff\": {},\n    \"adapters\": [{{\"name\": \"{}\", \"sequence\": {}}}],\n    \"adapters_r2\": [],\n    \"times\": 1,\n    \"error_rate\": {},\n    \"stringency\": {},\n    \"length_cutoff\": {},\n    \"max_length\": null,\n    \"phred_encoding\": 33,\n    \"trim_n\": false,\n    \"nextseq\": false,\n    \"rrbs\": false,\n    \"non_directional\": false,\n    \"poly_a\": false,\n    \"poly_g\": false,\n    \"clip_r1\": null,\n    \"clip_r2\": null,\n    \"three_prime_clip_r1\": null,\n    \"three_prime_clip_r2\": null,\n    \"max_n\": null,\n    \"discard_untrimmed\": false,\n    \"consider_already_trimmed\": null\n  }},\n",
        o.quality, biotrim_adapter_name(&adapter), biotrim_json_str(&adapter), o.errorRate, o.minOverlap, o.minLength
    );
    let _ = write!(
        s,
        "  \"read_processing\": {{\n    \"total_reads\": {},\n    \"reads_with_adapter\": {},\n    \"reads_written\": {},\n    \"reads_too_short\": {},\n    \"reads_too_long\": 0,\n    \"reads_too_many_n\": 0,\n    \"reads_discarded_untrimmed\": 0\n  }},\n",
        st.pairs, pick(st.adapterReads), st.kept, st.pairs - st.kept
    );
    let _ = write!(
        s,
        "  \"basepair_processing\": {{\n    \"total_bp_processed\": {},\n    \"quality_trimmed_bp\": {},\n    \"total_bp_written\": {}\n  }},\n",
        pick(st.basesIn), pick(st.qualityBases), pick(st.basesOut)
    );
    let _ = write!(
        s,
        "  \"adapter_trimming\": [\n    {{\n      \"name\": \"{}\",\n      \"sequence\": {},\n      \"type\": \"regular 3'\",\n      \"length\": {},\n      \"times_trimmed\": {},\n      \"length_distribution\": {{{}}}\n    }}\n  ],\n",
        biotrim_adapter_name(&adapter), biotrim_json_str(&adapter), adapter.len(), pick(st.adapterReads), dist.join(", ")
    );
    s.push_str("  \"poly_a_trimming\": {\"reads_trimmed\": 0, \"bases_removed\": 0},\n  \"poly_g_trimming\": {\"reads_trimmed\": 0, \"bases_removed\": 0},\n  \"rrbs\": {\"trimmed_3prime\": 0, \"trimmed_5prime\": 0, \"r2_clipped_5prime\": 0},\n");
    if paired {
        let _ = write!(
            s,
            "  \"pair_validation\": {{\n    \"pairs_analyzed\": {},\n    \"pairs_removed\": {},\n    \"pairs_removed_n\": 0,\n    \"pairs_removed_too_long\": 0,\n    \"r1_unpaired\": 0,\n    \"r2_unpaired\": 0\n  }},\n",
            st.pairs, st.pairs - st.kept
        );
    } else {
        s.push_str("  \"pair_validation\": null,\n");
    }
    s.push_str("  \"passthrough\": null\n}\n");
    s
}
