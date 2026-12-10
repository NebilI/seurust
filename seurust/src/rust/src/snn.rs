use crate::sparse::{build_dgcmatrix, csc_slots_from_sorted_triplets, doubles_uninit, CscSlots, CscView};
use extendr_api::prelude::*;
use rayon::prelude::*;
use sprs::{CsMat, TriMat};

fn scaled_snn(val: f64, k_f: f64) -> f64 {
    val / (k_f + (k_f - val))
}

fn scale_and_prune(val: f64, k_f: f64, prune: f64) -> Option<f64> {
    let scaled = scaled_snn(val, k_f);
    if scaled >= prune {
        Some(scaled)
    } else {
        None
    }
}

fn nn_ranked_data(nn_ranked: &RMatrix<f64>) -> &[f64] {
    nn_ranked
        .as_robj()
        .as_real_slice()
        .expect("numeric nn_ranked")
}

fn validate_nn_ranked_data(data: &[f64], n_cells: usize, k: usize) -> extendr_api::Result<()> {
    if n_cells == 0 || k == 0 {
        return Err(extendr_api::Error::Other(
            "nn_ranked must have at least one row and one column.".into(),
        ));
    }
    for &idx in data {
        if !idx.is_finite() || idx < 1.0 || idx > n_cells as f64 {
            return Err(extendr_api::Error::Other(format!(
                "nn_ranked contains an invalid neighbor index: {idx}."
            )));
        }
    }
    Ok(())
}

/// Flat neighbor lists plus inverted index. Duplicate ranks are summed,
/// matching Eigen `setFromTriplets`.
struct NeighborIndex {
    n_cells: usize,
    k: usize,
    has_dups: bool,
    nuniq: Vec<u32>,
    nbr: Vec<u32>,
    nbr_wt: Vec<u32>,
    inv_ptr: Vec<u32>,
    inv_cells: Vec<u32>,
    inv_wt: Vec<u32>,
}

fn build_neighbor_index(data: &[f64], n_cells: usize, k: usize) -> NeighborIndex {
    debug_assert!(n_cells <= u32::MAX as usize);
    let mut nuniq = vec![0u32; n_cells];
    let mut nbr = vec![0u32; n_cells.saturating_mul(k)];
    let mut nbr_wt = vec![0u32; n_cells.saturating_mul(k)];

    if n_cells >= 256 && k > 0 {
        let chunk_cells = (n_cells / (rayon::current_num_threads() * 2).max(1)).max(32);
        nuniq
            .par_chunks_mut(chunk_cells)
            .zip(nbr.par_chunks_mut(chunk_cells * k))
            .zip(nbr_wt.par_chunks_mut(chunk_cells * k))
            .enumerate()
            .for_each(|(c_idx, ((nu_c, nbr_c), wt_c))| {
                let base_cell = c_idx * chunk_cells;
                let mut tmp = vec![0u32; k];
                for offset in 0..nu_c.len() {
                    let cell = base_cell + offset;
                    for rank in 0..k {
                        tmp[rank] = unsafe { *data.get_unchecked(rank * n_cells + cell) } as u32 - 1;
                    }
                    tmp.sort_unstable();
                    let dst_base = offset * k;
                    let mut n = 0usize;
                    let mut idx = 0usize;
                    while idx < k {
                        let m = tmp[idx];
                        let mut w = 1u32;
                        idx += 1;
                        while idx < k && tmp[idx] == m {
                            w += 1;
                            idx += 1;
                        }
                        nbr_c[dst_base + n] = m;
                        wt_c[dst_base + n] = w;
                        n += 1;
                    }
                    nu_c[offset] = n as u32;
                }
            });
    } else {
        for rank in 0..k {
            let base = rank * n_cells;
            for cell in 0..n_cells {
                let m = data[base + cell] as u32 - 1;
                let start = cell * k;
                let n = nuniq[cell] as usize;
                if let Some(j) = nbr[start..start + n].iter().position(|&id| id == m) {
                    nbr_wt[start + j] += 1;
                } else {
                    nbr[start + n] = m;
                    nbr_wt[start + n] = 1;
                    nuniq[cell] += 1;
                }
            }
        }
    }

    let mut inv_count = vec![0u32; n_cells];
    let mut total_uniq = 0usize;
    for cell in 0..n_cells {
        let start = cell * k;
        let nu = nuniq[cell] as usize;
        total_uniq += nu;
        for j in 0..nu {
            inv_count[nbr[start + j] as usize] += 1;
        }
    }
    let has_dups = total_uniq != n_cells * k;
    let mut inv_ptr = vec![0u32; n_cells + 1];
    for m in 0..n_cells {
        inv_ptr[m + 1] = inv_ptr[m] + inv_count[m];
    }
    let total = inv_ptr[n_cells] as usize;
    let mut inv_cells = vec![0u32; total];
    let mut inv_wt = if has_dups { vec![0u32; total] } else { Vec::new() };
    let mut inv_next = inv_ptr.clone();
    if has_dups {
        for cell in 0..n_cells {
            let start = cell * k;
            for j in 0..nuniq[cell] as usize {
                let m = nbr[start + j] as usize;
                let pos = inv_next[m] as usize;
                inv_next[m] += 1;
                inv_cells[pos] = cell as u32;
                inv_wt[pos] = nbr_wt[start + j];
            }
        }
    } else {
        for cell in 0..n_cells {
            let start = cell * k;
            for j in 0..k {
                let m = unsafe { *nbr.get_unchecked(start + j) } as usize;
                let pos = unsafe {
                    let p = inv_next.get_unchecked_mut(m);
                    let cur = *p as usize;
                    *p = (cur + 1) as u32;
                    cur
                };
                unsafe { *inv_cells.get_unchecked_mut(pos) = cell as u32 };
            }
        }
    }

    NeighborIndex {
        n_cells,
        k,
        has_dups,
        nuniq,
        nbr,
        nbr_wt,
        inv_ptr,
        inv_cells,
        inv_wt,
    }
}

fn build_scaled_lut(k: usize) -> Vec<f64> {
    let k_f = k as f64;
    (0..=k).map(|c| scaled_snn(c as f64, k_f)).collect()
}

#[inline(always)]
fn lookup_scaled(count: u32, lut: &[f64], k_f: f64) -> f64 {
    let c = count as usize;
    if c < lut.len() {
        unsafe { *lut.get_unchecked(c) }
    } else {
        scaled_snn(count as f64, k_f)
    }
}

fn accumulate_column(
    index: &NeighborIndex,
    col: usize,
    k_f: f64,
    prune: f64,
    lut: &[f64],
    accum: &mut [u32],
    marks: &mut [u32],
    touched: &mut Vec<usize>,
    stamp: &mut u32,
    i_col: &mut Vec<i32>,
    x_col: &mut Vec<f64>,
) {
    *stamp = stamp.wrapping_add(1);
    if *stamp == 0 {
        marks.fill(0);
        *stamp = 1;
    }
    touched.clear();
    let start = col * index.k;
    if !index.has_dups {
        for j in 0..index.k {
            let m = unsafe { *index.nbr.get_unchecked(start + j) } as usize;
            let inv_lo = unsafe { *index.inv_ptr.get_unchecked(m) } as usize;
            let inv_hi = unsafe { *index.inv_ptr.get_unchecked(m + 1) } as usize;
            for pos in inv_lo..inv_hi {
                let row = unsafe { *index.inv_cells.get_unchecked(pos) as usize };
                unsafe {
                    let mark = marks.get_unchecked_mut(row);
                    if *mark == *stamp {
                        *accum.get_unchecked_mut(row) += 1;
                    } else {
                        *mark = *stamp;
                        *accum.get_unchecked_mut(row) = 1;
                        touched.push(row);
                    }
                }
            }
        }
    } else {
        let nuniq = index.nuniq[col] as usize;
        for j in 0..nuniq {
            let m = index.nbr[start + j] as usize;
            let col_weight = index.nbr_wt[start + j];
            let inv_lo = index.inv_ptr[m] as usize;
            let inv_hi = index.inv_ptr[m + 1] as usize;
            for pos in inv_lo..inv_hi {
                let row = unsafe { *index.inv_cells.get_unchecked(pos) as usize };
                let weight = unsafe { *index.inv_wt.get_unchecked(pos) } * col_weight;
                unsafe {
                    let mark = marks.get_unchecked_mut(row);
                    if *mark == *stamp {
                        *accum.get_unchecked_mut(row) += weight;
                    } else {
                        *mark = *stamp;
                        *accum.get_unchecked_mut(row) = weight;
                        touched.push(row);
                    }
                }
            }
        }
    }
    touched.retain(|&row| lookup_scaled(unsafe { *accum.get_unchecked(row) }, lut, k_f) >= prune);
    touched.sort_unstable();
    i_col.reserve(touched.len());
    x_col.reserve(touched.len());
    for &row in touched.iter() {
        i_col.push(row as i32);
        x_col.push(lookup_scaled(unsafe { *accum.get_unchecked(row) }, lut, k_f));
    }
}

/// SNN[i,l] = sum_m N[i,m] * N[l,m] where N counts neighbor multiplicity.
/// Uses inverted-index pair counting in O(n * k^2) instead of general SpGEMM.
fn compute_snn_counting_from_data(
    data: &[f64],
    n_cells: usize,
    k: usize,
    prune: f64,
) -> (i32, Vec<(usize, usize, f64)>) {
    let mut inv_count = vec![0usize; n_cells];
    for rank in 0..k {
        let base = rank * n_cells;
        for i in 0..n_cells {
            inv_count[data[base + i] as usize - 1] += 1;
        }
    }

    let mut inv_ptr = vec![0usize; n_cells + 1];
    for m in 0..n_cells {
        inv_ptr[m + 1] = inv_ptr[m] + inv_count[m];
    }

    let mut inv_cells = vec![0usize; n_cells * k];
    let mut inv_next = inv_ptr.clone();
    for rank in 0..k {
        let base = rank * n_cells;
        for i in 0..n_cells {
            let m = data[base + i] as usize - 1;
            let pos = inv_next[m];
            inv_next[m] += 1;
            inv_cells[pos] = i;
        }
    }

    let k_f = k as f64;
    let total_pairs: usize = (0..n_cells)
        .map(|m| {
            let len = inv_ptr[m + 1] - inv_ptr[m];
            len * len
        })
        .sum();
    let mut pairs = Vec::with_capacity(total_pairs);
    for m in 0..n_cells {
        let start = inv_ptr[m];
        let end = inv_ptr[m + 1];
        for a in start..end {
            let i = inv_cells[a];
            for b in start..end {
                let l = inv_cells[b];
                pairs.push(((i as u64) << 32) | (l as u64));
            }
        }
    }
    if pairs.is_empty() {
        return (n_cells as i32, Vec::new());
    }

    pairs.sort_unstable();

    let mut row_major: Vec<(usize, usize, f64)> = Vec::new();
    let mut idx = 0;
    while idx < pairs.len() {
        let key = pairs[idx];
        let row = (key >> 32) as usize;
        let col = (key & 0xFFFF_FFFF) as usize;
        let mut count = 1u32;
        idx += 1;
        while idx < pairs.len() && pairs[idx] == key {
            count += 1;
            idx += 1;
        }
        if let Some(scaled) = scale_and_prune(count as f64, k_f, prune) {
            row_major.push((row, col, scaled));
        }
    }

    let mut col_buckets = vec![Vec::new(); n_cells];
    for (row, col, val) in row_major {
        col_buckets[col].push((row, val));
    }

    let mut triplets = Vec::with_capacity(col_buckets.iter().map(|entries| entries.len()).sum());
    for (col, mut entries) in col_buckets.into_iter().enumerate() {
        entries.sort_unstable_by_key(|&(row, _)| row);
        for (row, val) in entries {
            triplets.push((row, col, val));
        }
    }

    (n_cells as i32, triplets)
}

/// Build the k-NN neighbor matrix in CSC form, summing duplicate ranks like Eigen.
fn neighbor_csc_from_data(data: &[f64], n_cells: usize, k: usize) -> CsMat<f64> {
    let mut tri = TriMat::new((n_cells, n_cells));
    for rank in 0..k {
        let base = rank * n_cells;
        for i in 0..n_cells {
            tri.add_triplet(i, data[base + i] as usize - 1, 1.0);
        }
    }

    tri.to_csc::<usize>()
}

fn compute_snn_sprs_triplets_from_data(
    data: &[f64],
    n_cells: usize,
    k: usize,
    prune: f64,
) -> (i32, Vec<(usize, usize, f64)>) {
    let neighbor = neighbor_csc_from_data(data, n_cells, k);
    let neighbor_t = neighbor.transpose_view().to_csc();
    let snn = (&neighbor * &neighbor_t).to_csc();
    let k_f = k as f64;
    let mut triplets = Vec::with_capacity(snn.nnz());
    for (col, col_vec) in snn.outer_iterator().enumerate() {
        for (row, &val) in col_vec.iter() {
            if let Some(scaled) = scale_and_prune(val, k_f, prune) {
                triplets.push((row, col, scaled));
            }
        }
    }
    (n_cells as i32, triplets)
}

fn csc_slots_to_triplets(slots: &CscSlots) -> Vec<(usize, usize, f64)> {
    let ncols = slots.ncols as usize;
    let mut triplets = Vec::with_capacity(slots.x.len());
    for col in 0..ncols {
        for idx in slots.p[col] as usize..slots.p[col + 1] as usize {
            triplets.push((slots.i[idx] as usize, col, slots.x[idx]));
        }
    }
    triplets
}

struct SnnChunk {
    col_lens: Vec<i32>,
    i_buf: Vec<i32>,
    x_buf: Vec<f64>,
}

fn compute_snn_chunks_from_data(
    data: &[f64],
    n_cells: usize,
    k: usize,
    prune: f64,
) -> Vec<SnnChunk> {
    let index = build_neighbor_index(data, n_cells, k);
    let k_f = k as f64;
    let lut = build_scaled_lut(k);

    if n_cells < 256 {
        let mut accum = vec![0u32; n_cells];
        let mut marks = vec![0u32; n_cells];
        let mut stamp = 1u32;
        let mut touched = Vec::new();
        let mut col_lens = Vec::with_capacity(n_cells);
        let mut i_buf = Vec::new();
        let mut x_buf = Vec::new();
        for col in 0..n_cells {
            let before = i_buf.len();
            accumulate_column(
                &index,
                col,
                k_f,
                prune,
                &lut,
                &mut accum,
                &mut marks,
                &mut touched,
                &mut stamp,
                &mut i_buf,
                &mut x_buf,
            );
            col_lens.push((i_buf.len() - before) as i32);
        }
        return vec![SnnChunk {
            col_lens,
            i_buf,
            x_buf,
        }];
    }

    let n_chunks = (rayon::current_num_threads() * 2).clamp(1, 64).min(n_cells);
    let chunk_size = n_cells.div_ceil(n_chunks);
    let ranges: Vec<(usize, usize)> = (0..n_chunks)
        .filter_map(|c| {
            let lo = c * chunk_size;
            let hi = (lo + chunk_size).min(n_cells);
            (lo < hi).then_some((lo, hi))
        })
        .collect();

    ranges
        .into_par_iter()
        .map(|(lo, hi)| {
            let mut accum = vec![0u32; n_cells];
            let mut marks = vec![0u32; n_cells];
            let mut stamp = 1u32;
            let mut touched = Vec::with_capacity(k * 4);
            let cols = hi - lo;
            let mut col_lens = Vec::with_capacity(cols);
            let mut i_buf = Vec::with_capacity(cols * k);
            let mut x_buf = Vec::with_capacity(cols * k);
            for col in lo..hi {
                let before = i_buf.len();
                accumulate_column(
                    &index,
                    col,
                    k_f,
                    prune,
                    &lut,
                    &mut accum,
                    &mut marks,
                    &mut touched,
                    &mut stamp,
                    &mut i_buf,
                    &mut x_buf,
                );
                col_lens.push((i_buf.len() - before) as i32);
            }
            SnnChunk {
                col_lens,
                i_buf,
                x_buf,
            }
        })
        .collect()
}

fn snn_chunks_to_csc(n_cells: usize, chunks: Vec<SnnChunk>) -> CscSlots {
    let nnz: usize = chunks.iter().map(|c| c.i_buf.len()).sum();
    let mut i = Vec::with_capacity(nnz);
    let mut x = Vec::with_capacity(nnz);
    let mut p = Vec::with_capacity(n_cells + 1);
    let mut offset = 0i32;
    p.push(0);
    for chunk in chunks {
        for len in chunk.col_lens {
            offset += len;
            p.push(offset);
        }
        i.extend_from_slice(&chunk.i_buf);
        x.extend_from_slice(&chunk.x_buf);
    }
    CscSlots {
        x,
        i,
        p,
        nrows: n_cells as i32,
        ncols: n_cells as i32,
    }
}

fn snn_chunks_to_r_dgcmatrix(n_cells: usize, chunks: &[SnnChunk]) -> extendr_api::Result<Robj> {
    let nnz: usize = chunks.iter().map(|c| c.i_buf.len()).sum();
    build_dgcmatrix(n_cells as i32, n_cells as i32, nnz, |x_s, i_s, p_s| {
        p_s[0] = 0;
        let mut col_idx = 0usize;
        let mut offset = 0usize;
        for chunk in chunks {
            let len = chunk.i_buf.len();
            i_s[offset..offset + len].copy_from_slice(&chunk.i_buf);
            x_s[offset..offset + len].copy_from_slice(&chunk.x_buf);
            for &clen in &chunk.col_lens {
                offset += clen as usize;
                col_idx += 1;
                p_s[col_idx] = offset as i32;
            }
        }
    })
}

/// Custom SNN kernel that avoids materializing and globally sorting every pair key.
fn compute_snn_accumulating_csc_from_data(
    data: &[f64],
    n_cells: usize,
    k: usize,
    prune: f64,
) -> CscSlots {
    let index = build_neighbor_index(data, n_cells, k);
    let k_f = k as f64;
    let lut = build_scaled_lut(k);
    let mut accum = vec![0u32; n_cells];
    let mut marks = vec![0u32; n_cells];
    let mut stamp = 1u32;
    let mut touched = Vec::new();
    let mut x = Vec::new();
    let mut i = Vec::new();
    let mut p = Vec::with_capacity(n_cells + 1);

    for col in 0..n_cells {
        p.push(x.len() as i32);
        accumulate_column(
            &index,
            col,
            k_f,
            prune,
            &lut,
            &mut accum,
            &mut marks,
            &mut touched,
            &mut stamp,
            &mut i,
            &mut x,
        );
    }
    p.push(x.len() as i32);

    CscSlots {
        x,
        i,
        p,
        nrows: n_cells as i32,
        ncols: n_cells as i32,
    }
}

fn compute_snn_accumulating_csc_parallel_from_data(
    data: &[f64],
    n_cells: usize,
    k: usize,
    prune: f64,
) -> CscSlots {
    let chunks = compute_snn_chunks_from_data(data, n_cells, k, prune);
    snn_chunks_to_csc(n_cells, chunks)
}

fn compute_snn_best_csc_from_data(data: &[f64], n_cells: usize, k: usize, prune: f64) -> CscSlots {
    let chunks = compute_snn_chunks_from_data(data, n_cells, k, prune);
    snn_chunks_to_csc(n_cells, chunks)
}

fn compute_snn_accumulating_from_data(
    data: &[f64],
    n_cells: usize,
    k: usize,
    prune: f64,
) -> (i32, Vec<(usize, usize, f64)>) {
    let slots = compute_snn_best_csc_from_data(data, n_cells, k, prune);
    (slots.nrows, csc_slots_to_triplets(&slots))
}

fn compute_snn_spgemm_triplets_from_data(
    data: &[f64],
    n_cells: usize,
    k: usize,
    prune: f64,
) -> (i32, Vec<(usize, usize, f64)>) {
    compute_snn_accumulating_from_data(data, n_cells, k, prune)
}

fn compute_snn_spgemm_triplets(
    nn_ranked: &RMatrix<f64>,
    prune: f64,
) -> (i32, Vec<(usize, usize, f64)>) {
    let n_cells = nn_ranked.nrows();
    let k = nn_ranked.ncols();
    let data = nn_ranked_data(nn_ranked);
    compute_snn_spgemm_triplets_from_data(data, n_cells, k, prune)
}

fn triplets_to_csc(n_cells: i32, triplets: Vec<(usize, usize, f64)>) -> CscSlots {
    csc_slots_from_sorted_triplets(n_cells, n_cells, triplets)
}

/// Core counting kernel: SpGEMM → scaled CSC triplets.
pub fn compute_snn_counting_triplets(
    nn_ranked: &RMatrix<f64>,
    prune: f64,
) -> (i32, Vec<(usize, usize, f64)>) {
    compute_snn_spgemm_triplets(nn_ranked, prune)
}

/// Compute SNN and return a dgCMatrix with slots written directly in R memory.
pub fn compute_snn_to_r_impl(nn_ranked: &RMatrix<f64>, prune: f64) -> extendr_api::Result<Robj> {
    let n_cells = nn_ranked.nrows();
    let k = nn_ranked.ncols();
    let data = nn_ranked_data(nn_ranked);
    validate_nn_ranked_data(data, n_cells, k)?;
    let chunks = compute_snn_chunks_from_data(data, n_cells, k, prune);
    snn_chunks_to_r_dgcmatrix(n_cells, &chunks)
}

/// Compute SNN = (neighbor_matrix * neighbor_matrix^T), scaled and pruned.
pub fn compute_snn_impl(nn_ranked: &RMatrix<f64>, prune: f64) -> extendr_api::Result<CscSlots> {
    let n_cells = nn_ranked.nrows();
    let k = nn_ranked.ncols();
    let data = nn_ranked_data(nn_ranked);
    validate_nn_ranked_data(data, n_cells, k)?;
    Ok(compute_snn_best_csc_from_data(data, n_cells, k, prune))
}

struct FmtBuf<'a> {
    buf: &'a mut [u8],
    len: usize,
}

impl std::fmt::Write for FmtBuf<'_> {
    fn write_str(&mut self, s: &str) -> std::fmt::Result {
        let bytes = s.as_bytes();
        let end = self.len + bytes.len();
        self.buf
            .get_mut(self.len..end)
            .ok_or(std::fmt::Error)?
            .copy_from_slice(bytes);
        self.len = end;
        Ok(())
    }
}

fn format_to(buf: &mut [u8], args: std::fmt::Arguments<'_>) -> usize {
    let mut writer = FmtBuf { buf, len: 0 };
    std::fmt::write(&mut writer, args).expect("format buffer");
    writer.len
}

fn strip_trailing_zeros(s: &str) -> &str {
    let bytes = s.as_bytes();
    let Some(dot) = bytes.iter().position(|&b| b == b'.') else {
        return s;
    };
    let mut end = bytes.len();
    while end > dot + 1 && bytes[end - 1] == b'0' {
        end -= 1;
    }
    if bytes[end - 1] == b'.' {
        end -= 1;
    }
    &s[..end]
}

fn push_usize(out: &mut Vec<u8>, mut n: usize) {
    if n == 0 {
        out.push(b'0');
        return;
    }
    let mut tmp = [0u8; 20];
    let mut i = tmp.len();
    while n > 0 {
        i -= 1;
        tmp[i] = b'0' + (n % 10) as u8;
        n /= 10;
    }
    out.extend_from_slice(&tmp[i..]);
}

/// Append a number the way C++ `std::setprecision(15)` prints it on a default
/// stream, without allocating a string per edge.
fn append_g15(out: &mut Vec<u8>, val: f64) {
    const PRECISION: i32 = 15;
    if val == 0.0 || !val.is_finite() {
        if val.is_nan() {
            out.extend_from_slice(b"nan");
        } else if val.is_infinite() {
            out.extend_from_slice(if val > 0.0 { b"inf" } else { b"-inf" });
        } else {
            out.push(b'0');
        }
        return;
    }

    let mut sci = [0u8; 64];
    let sci_len = format_to(
        &mut sci,
        format_args!("{:.*e}", (PRECISION - 1) as usize, val),
    );
    let sci_str = std::str::from_utf8(&sci[..sci_len]).expect("utf8 scientific format");
    let (mantissa, exp_str) = sci_str.split_once('e').expect("exponent");
    let exp: i32 = exp_str.parse().expect("integer exponent");

    if !(-4..PRECISION).contains(&exp) {
        let mantissa = strip_trailing_zeros(mantissa);
        out.extend_from_slice(mantissa.as_bytes());
        out.push(b'e');
        out.push(if exp < 0 { b'-' } else { b'+' });
        let abs_exp = exp.unsigned_abs() as usize;
        if abs_exp < 10 {
            out.push(b'0');
        }
        push_usize(out, abs_exp);
    } else {
        let decimals = (PRECISION - 1 - exp).max(0) as usize;
        let mut fixed = [0u8; 64];
        let n = format_to(&mut fixed, format_args!("{val:.decimals$}"));
        let rendered = std::str::from_utf8(&fixed[..n]).expect("utf8 fixed format");
        out.extend_from_slice(strip_trailing_zeros(rendered).as_bytes());
    }
}

struct G15Cache {
    keys: [u64; 64],
    vals: [[u8; 32]; 64],
    lens: [u8; 64],
    count: usize,
}

impl G15Cache {
    fn new() -> Self {
        Self {
            keys: [0u64; 64],
            vals: [[0u8; 32]; 64],
            lens: [0u8; 64],
            count: 0,
        }
    }

    #[inline]
    fn append(&mut self, out: &mut Vec<u8>, val: f64) {
        let bits = val.to_bits();
        for idx in 0..self.count {
            if self.keys[idx] == bits {
                let len = self.lens[idx] as usize;
                out.extend_from_slice(&self.vals[idx][..len]);
                return;
            }
        }
        let start = out.len();
        append_g15(out, val);
        let len = out.len() - start;
        if self.count < 64 && len <= 32 {
            let slot = self.count;
            self.keys[slot] = bits;
            self.vals[slot][..len].copy_from_slice(&out[start..]);
            self.lens[slot] = len as u8;
            self.count += 1;
        }
    }
}

pub fn write_edge_file_impl(
    snn: &CscView<'_>,
    filename: &str,
    _display_progress: bool,
) -> extendr_api::Result<()> {
    use std::fs::File;
    use std::io::Write;

    let io_err = |err: std::io::Error| {
        extendr_api::Error::Other(format!("failed to write edge file '{filename}': {err}"))
    };
    let ncols = snn.ncols as usize;
    let mut buf = Vec::with_capacity(snn.x.len().saturating_mul(16));
    let mut g15 = G15Cache::new();
    for col in 0..ncols {
        let start = snn.p[col] as usize;
        let end = snn.p[col + 1] as usize;
        let rows = &snn.i[start..end];
        let first = rows.partition_point(|&r| (r as usize) <= col);
        for idx in (start + first)..end {
            let row = snn.i[idx] as usize;
            push_usize(&mut buf, col);
            buf.push(b'\t');
            push_usize(&mut buf, row);
            buf.push(b'\t');
            g15.append(&mut buf, snn.x[idx]);
            buf.push(b'\n');
        }
    }
    let mut file = File::create(filename).map_err(io_err)?;
    file.write_all(&buf).map_err(io_err)?;
    Ok(())
}

fn write_edge_file_from_chunks(chunks: &[SnnChunk], filename: &str) -> extendr_api::Result<()> {
    use std::fs::File;
    use std::io::Write;

    let io_err = |err: std::io::Error| {
        extendr_api::Error::Other(format!("failed to write edge file '{filename}': {err}"))
    };
    let total_nnz: usize = chunks.iter().map(|c| c.i_buf.len()).sum();
    let mut buf = Vec::with_capacity(total_nnz.saturating_mul(16));
    let mut g15 = G15Cache::new();
    let mut col = 0usize;
    for chunk in chunks {
        let mut pos = 0usize;
        for &clen in &chunk.col_lens {
            let end = pos + clen as usize;
            let rows = &chunk.i_buf[pos..end];
            let first = rows.partition_point(|&r| (r as usize) <= col);
            for idx in (pos + first)..end {
                let row = chunk.i_buf[idx] as usize;
                push_usize(&mut buf, col);
                buf.push(b'\t');
                push_usize(&mut buf, row);
                buf.push(b'\t');
                g15.append(&mut buf, chunk.x_buf[idx]);
                buf.push(b'\n');
            }
            pos = end;
            col += 1;
        }
    }
    let mut file = File::create(filename).map_err(io_err)?;
    file.write_all(&buf).map_err(io_err)?;
    Ok(())
}

pub fn direct_snn_to_file_to_r_impl(
    nn_ranked: &RMatrix<f64>,
    prune: f64,
    _display_progress: bool,
    filename: &str,
) -> extendr_api::Result<Robj> {
    let n_cells = nn_ranked.nrows();
    let k = nn_ranked.ncols();
    let data = nn_ranked_data(nn_ranked);
    validate_nn_ranked_data(data, n_cells, k)?;
    let chunks = compute_snn_chunks_from_data(data, n_cells, k, prune);
    write_edge_file_from_chunks(&chunks, filename)?;
    snn_chunks_to_r_dgcmatrix(n_cells, &chunks)
}

pub fn direct_snn_to_file_impl(
    nn_ranked: &RMatrix<f64>,
    prune: f64,
    display_progress: bool,
    filename: &str,
) -> extendr_api::Result<CscSlots> {
    let snn = compute_snn_impl(nn_ranked, prune)?;
    write_edge_file_impl(&snn.as_view(), filename, display_progress)?;
    Ok(snn)
}

pub fn snn_smallest_nonzero_dist_impl(
    snn: CscView<'_>,
    mat: &RMatrix<f64>,
    n: i32,
    nearest_dist: &[f64],
) -> Doubles {
    let mat_nrows = mat.nrows();
    let mat_ncols = mat.ncols();
    let mat_data = mat.as_robj().as_real_slice().expect("numeric mat");
    let ncols = snn.ncols as usize;
    let n_req = n.max(0) as usize;

    let mut out = doubles_uninit(ncols);
    if ncols == 0 {
        return out;
    }
    let out_slice = out
        .as_robj_mut()
        .as_real_slice_mut()
        .expect("numeric output");

    let chunk_size = (ncols / (rayon::current_num_threads() * 4).max(1)).max(16);
    out_slice
        .par_chunks_mut(chunk_size)
        .enumerate()
        .for_each(|(chunk_idx, out_chunk)| {
            let col_start = chunk_idx * chunk_size;
            let mut order: Vec<usize> = Vec::new();
            let mut dists: Vec<f64> = Vec::new();
            let mut col_row: Vec<f64> = vec![0.0; mat_ncols];

            for (offset, dst) in out_chunk.iter_mut().enumerate() {
                let col = col_start + offset;
                let start = snn.p[col] as usize;
                let end = snn.p[col + 1] as usize;
                let len = end - start;
                if len == 0 || n_req == 0 {
                    *dst = 0.0;
                    continue;
                }
                let x_col = &snn.x[start..end];
                let i_col = &snn.i[start..end];

                order.clear();
                order.extend(0..len);
                order.sort_by(|&a, &b| {
                    x_col[a]
                        .partial_cmp(&x_col[b])
                        .unwrap_or(std::cmp::Ordering::Equal)
                });

                let n_i = n_req.min(len);
                let threshold = x_col[order[n_i - 1]];

                for f in 0..mat_ncols {
                    col_row[f] = unsafe { *mat_data.get_unchecked(f * mat_nrows + col) };
                }

                let nd = nearest_dist[col];
                dists.clear();
                for &ord in &order {
                    if dists.len() < n_i || x_col[ord] == threshold {
                        let cell = i_col[ord] as usize;
                        let mut sum_sq = 0.0;
                        for f in 0..mat_ncols {
                            let d =
                                unsafe { *mat_data.get_unchecked(f * mat_nrows + cell) } - col_row[f];
                            sum_sq += d * d;
                        }
                        let mut res = sum_sq.sqrt();
                        if nd > 0.0 {
                            res -= nd;
                            if res < 0.0 {
                                res = 0.0;
                            }
                        }
                        dists.push(res);
                    } else {
                        break;
                    }
                }

                *dst = if dists.len() > n_i {
                    dists.sort_by(|a, b| b.partial_cmp(a).unwrap_or(std::cmp::Ordering::Equal));
                    dists[..n_i].iter().sum::<f64>() / n_i as f64
                } else if dists.is_empty() {
                    0.0
                } else {
                    dists.iter().sum::<f64>() / dists.len() as f64
                };
            }
        });

    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sparse::csc_slots_from_triplets;
    use crate::utils::csc_to_dense;

    fn assert_triplets_close(
        got: &[(usize, usize, f64)],
        expected: &[(usize, usize, f64)],
        tolerance: f64,
    ) {
        assert_eq!(got.len(), expected.len(), "triplet lengths differ");
        for (idx, (g, e)) in got.iter().zip(expected.iter()).enumerate() {
            assert_eq!((g.0, g.1), (e.0, e.1), "triplet index mismatch at {idx}");
            if g.2.is_infinite() || e.2.is_infinite() {
                assert_eq!(g.2, e.2, "triplet value mismatch at {idx}");
                continue;
            }
            assert!(
                (g.2 - e.2).abs() <= tolerance,
                "triplet value mismatch at {idx}: {} vs {}",
                g.2,
                e.2
            );
        }
    }

    fn patterned_nn_data(n: usize, k: usize, seed: usize) -> Vec<f64> {
        let mut data = vec![0.0; n * k];
        for rank in 0..k {
            let base = rank * n;
            for cell in 0..n {
                let val = (cell
                    .wrapping_mul(1_103_515_245)
                    .wrapping_add(rank.wrapping_mul(12_345))
                    .wrapping_add(seed))
                    % n;
                data[base + cell] = (val + 1) as f64;
            }
        }
        data
    }

    fn format_g15(val: f64) -> String {
        let mut buf = Vec::new();
        super::append_g15(&mut buf, val);
        String::from_utf8(buf).unwrap()
    }

    #[test]
    fn format_g15_matches_cpp_setprecision_15() {
        assert_eq!(format_g15(1.0), "1");
        assert_eq!(format_g15(0.5), "0.5");
        assert_eq!(format_g15(1.0 / 3.0), "0.333333333333333");
        assert_eq!(format_g15(1.0 / 19.0), "0.0526315789473684");
        assert_eq!(format_g15(2.0 / 3.0), "0.666666666666667");
        assert_eq!(format_g15(0.0), "0");
        assert_eq!(format_g15(1.5e-5), "1.5e-05");
        assert_eq!(format_g15(0.0001), "0.0001");
        assert_eq!(format_g15(123456.0), "123456");
        assert_eq!(format_g15(1e15), "1e+15");
        assert_eq!(format_g15(-0.25), "-0.25");
    }

    #[test]
    fn scale_and_prune_matches_formula() {
        let k_f = 20.0;
        let val = 5.0;
        let scaled = scale_and_prune(val, k_f, 0.0).unwrap();
        assert!((scaled - val / (k_f + (k_f - val))).abs() < 1e-12);
    }

    #[test]
    fn counting_kernel_matches_sprs_with_duplicate_neighbor_ranks() {
        let n = 3usize;
        let k = 3usize;
        // Cell 0 lists neighbor 1 twice; cell 1 lists neighbor 0 once.
        let mut data = vec![0.0; n * k];
        data[0] = 2.0;
        data[1] = 2.0;
        data[2] = 1.0;
        data[3] = 2.0;
        data[4] = 1.0;
        data[5] = 3.0;
        data[6] = 1.0;
        data[7] = 2.0;
        data[8] = 3.0;

        let (_, triplets) = compute_snn_counting_from_data(&data, n, k, 0.0);
        let csc = triplets_to_csc(n as i32, triplets);

        let mut tri = TriMat::new((n, n));
        for j in 0..k {
            let base = j * n;
            for i in 0..n {
                tri.add_triplet(i, data[base + i] as usize - 1, 1.0);
            }
        }
        let neighbor = tri.to_csc::<usize>();
        let neighbor_t = neighbor.transpose_view().to_csc();
        let snn = &neighbor * &neighbor_t;

        let k_f = k as f64;
        let mut ref_triplets = Vec::new();
        for (col, col_vec) in snn.outer_iterator().enumerate() {
            for (row, &val) in col_vec.iter() {
                if let Some(scaled) = scale_and_prune(val, k_f, 0.0) {
                    ref_triplets.push((row, col, scaled));
                }
            }
        }
        ref_triplets.sort_unstable_by_key(|&(r, c, _)| (c, r));
        let ref_csc = csc_slots_from_triplets(n as i32, n as i32, ref_triplets);

        let dense_got = csc_to_dense(&csc);
        let dense_ref = csc_to_dense(&ref_csc);
        for r in 0..n {
            for c in 0..n {
                assert!(
                    (dense_got[[r, c]] - dense_ref[[r, c]]).abs() < 1e-10,
                    "mismatch at ({r},{c}): {} vs {}",
                    dense_got[[r, c]],
                    dense_ref[[r, c]]
                );
            }
        }
    }

    #[test]
    fn spgemm_kernel_matches_sprs_reference() {
        let n = 4usize;
        let k = 2usize;
        let mut data = vec![0.0; n * k];
        data[0] = 1.0;
        data[1] = 2.0;
        data[2] = 1.0;
        data[3] = 3.0;
        data[4] = 2.0;
        data[5] = 1.0;
        data[6] = 3.0;
        data[7] = 4.0;

        let (_, triplets) = compute_snn_spgemm_triplets_from_data(&data, n, k, 0.0);
        let csc = triplets_to_csc(n as i32, triplets);

        let mut tri = TriMat::new((n, n));
        for j in 0..k {
            let base = j * n;
            for i in 0..n {
                tri.add_triplet(i, data[base + i] as usize - 1, 1.0);
            }
        }
        let neighbor = tri.to_csc::<usize>();
        let neighbor_t = neighbor.transpose_view().to_csc();
        let snn = &neighbor * &neighbor_t;

        let mut ref_triplets = Vec::new();
        let k_f = k as f64;
        for (col, col_vec) in snn.outer_iterator().enumerate() {
            for (row, &val) in col_vec.iter() {
                if let Some(scaled) = scale_and_prune(val, k_f, 0.0) {
                    ref_triplets.push((row, col, scaled));
                }
            }
        }
        ref_triplets.sort_unstable_by_key(|&(r, c, _)| (c, r));
        let ref_csc = csc_slots_from_triplets(n as i32, n as i32, ref_triplets);

        let dense_got = csc_to_dense(&csc);
        let dense_ref = csc_to_dense(&ref_csc);
        assert_eq!(dense_got.dim(), dense_ref.dim());
        for r in 0..n {
            for c in 0..n {
                assert!(
                    (dense_got[[r, c]] - dense_ref[[r, c]]).abs() < 1e-10,
                    "mismatch at ({r},{c}): {} vs {}",
                    dense_got[[r, c]],
                    dense_ref[[r, c]]
                );
            }
        }
    }

    #[test]
    fn accumulating_kernel_matches_sprs_with_duplicate_neighbor_ranks_and_pruning() {
        let n = 5usize;
        let k = 4usize;
        let data = vec![
            1.0, 2.0, 3.0, 4.0, 5.0, 1.0, 2.0, 1.0, 4.0, 4.0, 2.0, 3.0, 3.0, 5.0, 5.0, 2.0, 2.0,
            3.0, 5.0, 1.0,
        ];

        for prune in [0.0, 0.01, 0.5] {
            let (_, got) = compute_snn_accumulating_from_data(&data, n, k, prune);
            let (_, expected) = compute_snn_sprs_triplets_from_data(&data, n, k, prune);
            assert_triplets_close(&got, &expected, 1e-12);
        }
    }

    #[test]
    fn accumulating_kernel_matches_sprs_for_larger_patterned_inputs() {
        for &(n, k, seed, prune) in &[(50usize, 20usize, 7usize, 0.0), (200, 20, 19, 0.01)] {
            let data = patterned_nn_data(n, k, seed);
            let (_, got) = compute_snn_accumulating_from_data(&data, n, k, prune);
            let (_, expected) = compute_snn_sprs_triplets_from_data(&data, n, k, prune);
            assert_triplets_close(&got, &expected, 1e-12);
        }
    }

    #[test]
    #[ignore]
    fn benchmark_snn_rust_kernels() {
        use std::time::Instant;

        for &(n, k, reps) in &[(500usize, 20usize, 10usize), (2000, 20, 5)] {
            let data = patterned_nn_data(n, k, 11);

            let start = Instant::now();
            let mut sprs_nnz = 0usize;
            for _ in 0..reps {
                let (_, triplets) = compute_snn_sprs_triplets_from_data(&data, n, k, 0.01);
                sprs_nnz += triplets.len();
            }
            let sprs_elapsed = start.elapsed();

            let start = Instant::now();
            let mut counting_nnz = 0usize;
            for _ in 0..reps {
                let (_, triplets) = compute_snn_counting_from_data(&data, n, k, 0.01);
                counting_nnz += triplets.len();
            }
            let counting_elapsed = start.elapsed();

            let start = Instant::now();
            let mut accumulating_nnz = 0usize;
            for _ in 0..reps {
                let (_, triplets) = compute_snn_accumulating_from_data(&data, n, k, 0.01);
                accumulating_nnz += triplets.len();
            }
            let accumulating_elapsed = start.elapsed();

            assert_eq!(sprs_nnz, counting_nnz);
            assert_eq!(sprs_nnz, accumulating_nnz);
            eprintln!(
                "ComputeSNN Rust kernels n={n}, k={k}, reps={reps}: sprs={:?}, counting={:?}, accumulating={:?}",
                sprs_elapsed, counting_elapsed, accumulating_elapsed
            );
        }
    }
}
