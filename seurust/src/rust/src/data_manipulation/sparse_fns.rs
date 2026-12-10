use crate::sparse::{build_dgcmatrix, rmatrix_with_data, CscSlots, CscView, CsrView, RowIndex};
use crate::utils::par_col_chunk_map;
use extendr_api::prelude::*;
use extendr_api::GetSexp;
extern "C" {
    fn unif_rand() -> f64;
}
use rayon::prelude::*;
use std::collections::HashMap;

fn log1p(x: f64) -> f64 {
    x.ln_1p()
}

fn expm1(x: f64) -> f64 {
    x.exp_m1()
}

fn log_norm_column(values: &mut [f64], scale: f64) {
    let sum: f64 = values.iter().sum();
    for value in values.iter_mut() {
        *value = log1p(*value / sum * scale);
    }
}

/// 4-way unrolled sum to hide floating-point addition latency.
#[inline]
fn sum_f64_unrolled(vals: &[f64]) -> f64 {
    let mut s0 = 0.0;
    let mut s1 = 0.0;
    let mut s2 = 0.0;
    let mut s3 = 0.0;
    let mut chunks = vals.chunks_exact(4);
    for c in chunks.by_ref() {
        s0 += c[0];
        s1 += c[1];
        s2 += c[2];
        s3 += c[3];
    }
    let mut rem = 0.0;
    for &v in chunks.remainder() {
        rem += v;
    }
    (s0 + s1) + (s2 + s3) + rem
}

/// Write `log1p(x / colsum * scale)` for each CSC column into `x_out`.
///
/// Uses a per-column lazy 32-entry lookup table for small integer UMI counts
/// (`1..=32`), which gives bit-identical results to `log1p(value * factor)`
/// while eliminating redundant `log1p` calls on typical scRNA-seq count data.
pub fn log_norm_impl(x_in: &[f64], x_out: &mut [f64], p: &[i32], ncols: usize, scale_factor: i32) {
    debug_assert_eq!(x_in.len(), x_out.len());
    if ncols == 0 {
        return;
    }
    let scale = scale_factor as f64;
    let out_addr = x_out.as_mut_ptr() as usize;
    let run_col = |col: usize| {
        let start = p[col] as usize;
        let end = p[col + 1] as usize;
        if start == end {
            return;
        }
        let src = &x_in[start..end];
        let dst = unsafe {
            std::slice::from_raw_parts_mut((out_addr as *mut f64).add(start), end - start)
        };
        let sum = sum_f64_unrolled(src);
        let factor = scale / sum;
        if src.len() >= 16 {
            let mut lut = [0.0f64; 32];
            let mut mask: u32 = 0;
            for (dest, &value) in dst.iter_mut().zip(src) {
                let iv = value as i32;
                if (1..=32).contains(&iv) && (iv as f64) == value {
                    let idx = (iv - 1) as usize;
                    let bit = 1u32 << idx;
                    if (mask & bit) == 0 {
                        lut[idx] = log1p(value * factor);
                        mask |= bit;
                    }
                    *dest = lut[idx];
                } else {
                    *dest = log1p(value * factor);
                }
            }
        } else {
            for (dest, &value) in dst.iter_mut().zip(src) {
                *dest = log1p(value * factor);
            }
        }
    };

    if x_in.len() < 16_384 || ncols < 4 {
        for col in 0..ncols {
            run_col(col);
        }
    } else {
        (0..ncols).into_par_iter().for_each(run_col);
    }
}

pub fn log_norm_in_place(x: &mut [f64], p: &[i32], ncols: usize, scale_factor: i32) {
    let scale = scale_factor as f64;
    let addr = x.as_mut_ptr() as usize;
    (0..ncols).into_par_iter().for_each(|col| {
        let start = p[col] as usize;
        let end = p[col + 1] as usize;
        let values =
            unsafe { std::slice::from_raw_parts_mut((addr as *mut f64).add(start), end - start) };
        log_norm_column(values, scale);
    });
}

pub fn log_norm_owned_impl(mat: &mut CscSlots, scale_factor: i32, _display_progress: bool) {
    let ncols = mat.ncols as usize;
    log_norm_in_place(&mut mat.x, &mat.p, ncols, scale_factor);
}

#[inline(always)]
fn sample_unit_open() -> f64 {
    // Bit-identical to R's Rf_runif(0.0, 1.0) without NaN/bounds check overhead.
    loop {
        let u = unsafe { unif_rand() };
        if u > 0.0 && u < 1.0 {
            return u;
        }
    }
}

pub fn run_umi_sampling_into(
    view: CscView<'_>,
    x_out: &mut [f64],
    sample_val: i32,
    upsample: bool,
) {
    debug_assert_eq!(view.x.len(), x_out.len());
    let target = sample_val as f64;
    let ncols = view.ncols as usize;

    for col in 0..ncols {
        let start = view.p[col] as usize;
        let end = view.p[col + 1] as usize;
        let src = &view.x[start..end];
        let dst = &mut x_out[start..end];
        let mut col_sum = 0.0;
        for &v in src {
            col_sum += v;
        }
        if upsample || col_sum > target {
            let scale = target / col_sum;
            for (d, &val) in dst.iter_mut().zip(src) {
                let entry = val * scale;
                let floor = entry.floor();
                let frac = entry - floor;
                *d = if frac != 0.0 {
                    let rn = sample_unit_open();
                    if frac <= rn { floor } else { floor + 1.0 }
                } else {
                    entry
                };
            }
        } else {
            dst.copy_from_slice(src);
        }
    }
}

pub fn run_umi_sampling_per_cell_into(
    view: CscView<'_>,
    x_out: &mut [f64],
    sample_val: &[f64],
    upsample: bool,
) {
    debug_assert_eq!(view.x.len(), x_out.len());
    let ncols = view.ncols as usize;

    for col in 0..ncols {
        let start = view.p[col] as usize;
        let end = view.p[col + 1] as usize;
        let src = &view.x[start..end];
        let dst = &mut x_out[start..end];
        let mut col_sum = 0.0;
        for &v in src {
            col_sum += v;
        }
        let target = sample_val[col];
        if upsample || col_sum > target {
            let scale = target / col_sum;
            for (d, &val) in dst.iter_mut().zip(src) {
                let entry = val * scale;
                let floor = entry.floor();
                let frac = entry - floor;
                *d = if frac != 0.0 {
                    let rn = sample_unit_open();
                    if frac <= rn { floor } else { floor + 1.0 }
                } else {
                    entry
                };
            }
        } else {
            dst.copy_from_slice(src);
        }
    }
}

pub fn run_umi_sampling_impl(mut mat: CscSlots, sample_val: i32, upsample: bool) -> CscSlots {
    let mut x_out = vec![0.0; mat.x.len()];
    run_umi_sampling_into(mat.as_view(), &mut x_out, sample_val, upsample);
    mat.x = x_out;
    mat
}

pub fn run_umi_sampling_per_cell_impl(
    mut mat: CscSlots,
    sample_val: &[f64],
    upsample: bool,
) -> CscSlots {
    let mut x_out = vec![0.0; mat.x.len()];
    run_umi_sampling_per_cell_into(mat.as_view(), &mut x_out, sample_val, upsample);
    mat.x = x_out;
    mat
}

/// R interns CHARSXP values, so equal names share a pointer.
pub(crate) fn char_key(name: &Rstr) -> usize {
    unsafe { name.get() as usize }
}

pub fn row_merge_matrices_impl(
    mat1: CsrView<'_>,
    mat2: CsrView<'_>,
    mat1_rownames: &Strings,
    mat2_rownames: &Strings,
    all_rownames: &Strings,
) -> CscSlots {
    let mut mat1_map: HashMap<usize, usize> = HashMap::with_capacity(mat1_rownames.len());
    for (idx, name) in mat1_rownames.iter().enumerate() {
        mat1_map.insert(char_key(name), idx);
    }
    let mut mat2_map: HashMap<usize, usize> = HashMap::with_capacity(mat2_rownames.len());
    for (idx, name) in mat2_rownames.iter().enumerate() {
        mat2_map.insert(char_key(name), idx);
    }

    let num_rows = all_rownames.len();
    let num_col1 = mat1.ncols as usize;
    let num_cols = num_col1 + mat2.ncols as usize;

    // usize::MAX marks a name missing from that input.
    let mut src1 = vec![usize::MAX; num_rows];
    let mut src2 = vec![usize::MAX; num_rows];
    for (row, name) in all_rownames.iter().enumerate() {
        let key = char_key(name);
        if let Some(&src) = mat1_map.get(&key) {
            src1[row] = src;
        }
        if let Some(&src) = mat2_map.get(&key) {
            src2[row] = src;
        }
    }

    // Count nonzeros per output column, then scatter. CSR rows are addressed
    // from `p` in constant time, and rows are filled in order so each column
    // ends up sorted without a triplet sort.
    let mut col_counts = vec![0usize; num_cols];
    let mut nnz = 0usize;
    for row in 0..num_rows {
        if src1[row] != usize::MAX {
            let start = mat1.p[src1[row]] as usize;
            let end = mat1.p[src1[row] + 1] as usize;
            nnz += end - start;
            for idx in start..end {
                col_counts[mat1.j[idx] as usize] += 1;
            }
        }
        if src2[row] != usize::MAX {
            let start = mat2.p[src2[row]] as usize;
            let end = mat2.p[src2[row] + 1] as usize;
            nnz += end - start;
            for idx in start..end {
                col_counts[num_col1 + mat2.j[idx] as usize] += 1;
            }
        }
    }

    let mut p = vec![0i32; num_cols + 1];
    let mut cursor = vec![0usize; num_cols];
    let mut acc = 0usize;
    for col in 0..num_cols {
        p[col] = acc as i32;
        cursor[col] = acc;
        acc += col_counts[col];
    }
    p[num_cols] = acc as i32;

    let mut i = vec![0i32; nnz];
    let mut x = vec![0.0; nnz];
    for row in 0..num_rows {
        let row_i = row as i32;
        if src1[row] != usize::MAX {
            let start = mat1.p[src1[row]] as usize;
            let end = mat1.p[src1[row] + 1] as usize;
            for idx in start..end {
                let col = mat1.j[idx] as usize;
                let dest = cursor[col];
                cursor[col] = dest + 1;
                i[dest] = row_i;
                x[dest] = mat1.x[idx];
            }
        }
        if src2[row] != usize::MAX {
            let start = mat2.p[src2[row]] as usize;
            let end = mat2.p[src2[row] + 1] as usize;
            for idx in start..end {
                let col = num_col1 + mat2.j[idx] as usize;
                let dest = cursor[col];
                cursor[col] = dest + 1;
                i[dest] = row_i;
                x[dest] = mat2.x[idx];
            }
        }
    }

    CscSlots {
        x,
        i,
        p,
        nrows: num_rows as i32,
        ncols: num_cols as i32,
    }
}

fn scale_clip(value: f64, scale_max: f64) -> f64 {
    if value > scale_max {
        scale_max
    } else {
        value
    }
}

fn gene_mean_sdev(
    view: &CscView<'_>,
    row_index: &RowIndex,
    gene: usize,
    n_cells: usize,
    scale: bool,
    center: bool,
) -> (f64, f64) {
    let range = row_index.row_range(gene);
    let col_mean: f64 = (range.start..range.end)
        .map(|pos| view.x[row_index.row_x_idx[pos]])
        .sum::<f64>()
        / n_cells as f64;

    let mut col_sdev = 1.0;
    if scale {
        let nn_zero = range.len();
        let mut var_sum = 0.0;
        if center {
            for pos in range.clone() {
                let val = view.x[row_index.row_x_idx[pos]];
                var_sum += (val - col_mean).powi(2);
            }
            var_sum += col_mean.powi(2) * (n_cells - nn_zero) as f64;
        } else {
            var_sum = (range.start..range.end)
                .map(|pos| view.x[row_index.row_x_idx[pos]].powi(2))
                .sum();
        }
        col_sdev = (var_sum / (n_cells - 1) as f64).sqrt();
    }

    let mean = if center { col_mean } else { 0.0 };
    (mean, col_sdev)
}

fn feature_row_map(nrows: usize, features: &[i32]) -> (usize, Vec<i32>) {
    if features.is_empty() {
        (nrows, (0..nrows as i32).collect())
    } else {
        (features.len(), features.to_vec())
    }
}

/// Scale sparse rows, optionally a 0-based feature subset, matching Seurat 5.6.
pub fn fast_sparse_row_scale_impl(
    view: CscView<'_>,
    features: &[i32],
    scale: bool,
    center: bool,
    scale_max: f64,
    _display_progress: bool,
) -> RMatrix<f64> {
    let n_genes = view.nrows as usize;
    let n_cells = view.ncols as usize;
    let all_features = features.is_empty();
    let (n_sel, gmap) = if all_features {
        (n_genes, Vec::new())
    } else {
        let mut map = vec![-1i32; n_genes];
        for (out_row, &src) in features.iter().enumerate() {
            if src >= 0 {
                let src = src as usize;
                if src < n_genes {
                    map[src] = out_row as i32;
                }
            }
        }
        (features.len(), map)
    };

    let accs = par_col_chunk_map(view.p, n_cells, |c0, c1| {
        let mut acc = vec![[0.0f64; 2]; n_sel];
        if all_features {
            scan_chunk_rows(&view, c0, c1, |row, value| unsafe {
                let slot = acc.get_unchecked_mut(row);
                slot[0] += value;
                slot[1] += value * value;
            });
        } else {
            scan_chunk_rows(&view, c0, c1, |src, value| {
                let mapped = unsafe { *gmap.get_unchecked(src) };
                if mapped >= 0 {
                    let slot = unsafe { acc.get_unchecked_mut(mapped as usize) };
                    slot[0] += value;
                    slot[1] += value * value;
                }
            });
        }
        acc
    });

    let clip = scale_max.is_finite();
    let mut mu = vec![0.0; n_sel];
    let mut inv_sigma = vec![0.0; n_sel];
    let mut zero_value = vec![0.0; n_sel];
    let mut valid = vec![false; n_sel];
    let cols_d = n_cells as f64;
    let denom = (n_cells.max(2) - 1) as f64;
    for row in 0..n_sel {
        let mut sum = 0.0;
        let mut sq_sum = 0.0;
        for acc in &accs {
            sum += acc[row][0];
            sq_sum += acc[row][1];
        }
        let mean = if n_cells == 0 { 0.0 } else { sum / cols_d };
        mu[row] = if center { mean } else { 0.0 };
        let sigma = if scale {
            let variance_numerator = if center {
                sq_sum - (sum * sum / cols_d)
            } else {
                sq_sum
            };
            (variance_numerator / denom).sqrt()
        } else {
            1.0
        };
        if sigma > 0.0 && sigma.is_finite() {
            valid[row] = true;
            inv_sigma[row] = 1.0 / sigma;
            let mut z = (0.0 - mu[row]) * inv_sigma[row];
            if clip {
                z = scale_clip(z, scale_max);
            }
            zero_value[row] = z;
        }
    }

    let cols_per_chunk = (n_cells / (rayon::current_num_threads() * 4).max(1)).max(16);
    rmatrix_with_data(n_sel, n_cells, |data| {
        if n_sel == 0 || n_cells == 0 {
            return;
        }
        data.par_chunks_mut(n_sel * cols_per_chunk)
            .enumerate()
            .for_each(|(chunk_idx, chunk)| {
                let col_start = chunk_idx * cols_per_chunk;
                let chunk_cols = chunk.len() / n_sel;
                for offset in 0..chunk_cols {
                    let col = col_start + offset;
                    let out_col = &mut chunk[offset * n_sel..(offset + 1) * n_sel];
                    out_col.copy_from_slice(&zero_value);
                    let p0 = view.p[col] as usize;
                    let p1 = view.p[col + 1] as usize;
                    if all_features {
                        for ptr in p0..p1 {
                            let row = unsafe { *view.i.get_unchecked(ptr) as usize };
                            if unsafe { *valid.get_unchecked(row) } {
                                let mut value = (unsafe { *view.x.get_unchecked(ptr) }
                                    - unsafe { *mu.get_unchecked(row) })
                                    * unsafe { *inv_sigma.get_unchecked(row) };
                                if clip {
                                    value = scale_clip(value, scale_max);
                                }
                                unsafe {
                                    *out_col.get_unchecked_mut(row) = value;
                                }
                            }
                        }
                    } else {
                        for ptr in p0..p1 {
                            let mapped = unsafe { *gmap.get_unchecked(*view.i.get_unchecked(ptr) as usize) };
                            if mapped >= 0 {
                                let row = mapped as usize;
                                if unsafe { *valid.get_unchecked(row) } {
                                    let mut value = (unsafe { *view.x.get_unchecked(ptr) }
                                        - unsafe { *mu.get_unchecked(row) })
                                        * unsafe { *inv_sigma.get_unchecked(row) };
                                    if clip {
                                        value = scale_clip(value, scale_max);
                                    }
                                    unsafe {
                                        *out_col.get_unchecked_mut(row) = value;
                                    }
                                }
                            }
                        }
                    }
                }
            });
    })
}

pub fn fast_sparse_row_scale_with_known_stats_impl(
    view: CscView<'_>,
    mu: &[f64],
    sigma: &[f64],
    scale: bool,
    center: bool,
    scale_max: f64,
    _display_progress: bool,
) -> RMatrix<f64> {
    let n_genes = view.nrows as usize;
    let n_cells = view.ncols as usize;
    let mut col_mean = vec![0.0; n_genes];
    let mut inv_sdev = vec![0.0; n_genes];
    let mut zero_value = vec![0.0; n_genes];
    for gene in 0..n_genes {
        let mean = if center { mu[gene] } else { 0.0 };
        let sdev = if scale { sigma[gene] } else { 1.0 };
        col_mean[gene] = mean;
        inv_sdev[gene] = 1.0 / sdev;
        zero_value[gene] = scale_clip((0.0 - mean) * inv_sdev[gene], scale_max);
    }

    let cols_per_chunk = (n_cells / (rayon::current_num_threads() * 4).max(1)).max(16);
    rmatrix_with_data(n_genes, n_cells, |data| {
        if n_genes == 0 || n_cells == 0 {
            return;
        }
        data.par_chunks_mut(n_genes * cols_per_chunk)
            .enumerate()
            .for_each(|(chunk_idx, chunk)| {
                let col_start = chunk_idx * cols_per_chunk;
                let chunk_cols = chunk.len() / n_genes;
                for offset in 0..chunk_cols {
                    let col = col_start + offset;
                    let out_col = &mut chunk[offset * n_genes..(offset + 1) * n_genes];
                    out_col.copy_from_slice(&zero_value);
                    let p0 = view.p[col] as usize;
                    let p1 = view.p[col + 1] as usize;
                    for ptr in p0..p1 {
                        let row = unsafe { *view.i.get_unchecked(ptr) as usize };
                        let val = (unsafe { *view.x.get_unchecked(ptr) }
                            - unsafe { *col_mean.get_unchecked(row) })
                            * unsafe { *inv_sdev.get_unchecked(row) };
                        unsafe {
                            *out_col.get_unchecked_mut(row) = scale_clip(val, scale_max);
                        }
                    }
                }
            });
    })
}

fn scan_chunk_rows(
    view: &CscView<'_>,
    col_start: usize,
    col_end: usize,
    visit: impl FnMut(usize, f64),
) {
    if col_start >= col_end {
        return;
    }
    let start = view.p[col_start] as usize;
    let end = view.p[col_end] as usize;
    let mut visit = visit;
    for idx in start..end {
        visit(view.i[idx] as usize, view.x[idx]);
    }
}

fn reduce_f64_rows(accs: &[Vec<f64>], n_rows: usize) -> Vec<f64> {
    if accs.is_empty() {
        return vec![0.0; n_rows];
    }
    if accs.len() == 1 {
        return accs[0].clone();
    }
    let mut out = vec![0.0; n_rows];
    let chunk = n_rows.div_ceil(accs.len()).max(1);
    out.par_chunks_mut(chunk).enumerate().for_each(|(b, dest)| {
        let g0 = b * chunk;
        for (j, slot) in dest.iter_mut().enumerate() {
            let mut sum = 0.0;
            for acc in accs {
                sum += acc[g0 + j];
            }
            *slot = sum;
        }
    });
    out
}

fn reduce_f64_usize_rows(accs: &[(Vec<f64>, Vec<usize>)], n_rows: usize) -> (Vec<f64>, Vec<usize>) {
    if accs.is_empty() {
        return (vec![0.0; n_rows], vec![0; n_rows]);
    }
    if accs.len() == 1 {
        return accs[0].clone();
    }
    let mut sums = vec![0.0; n_rows];
    let mut counts = vec![0usize; n_rows];
    let chunk = n_rows.div_ceil(accs.len()).max(1);
    sums.par_chunks_mut(chunk)
        .zip(counts.par_chunks_mut(chunk))
        .enumerate()
        .for_each(|(b, (sum_out, count_out))| {
            let g0 = b * chunk;
            for j in 0..sum_out.len() {
                let mut sum = 0.0;
                let mut count = 0usize;
                for acc in accs {
                    sum += acc.0[g0 + j];
                    count += acc.1[g0 + j];
                }
                sum_out[j] = sum;
                count_out[j] = count;
            }
        });
    (sums, counts)
}

/// Parallel per-row sums over CSC columns.
///
/// Columns are split into one nnz-balanced chunk per rayon thread so each
/// accumulator is allocated once per thread, not once per work-stealing split.
fn par_row_sums(view: &CscView<'_>, step: &(impl Fn(usize, f64, &mut f64) + Sync)) -> Vec<f64> {
    let n_genes = view.nrows as usize;
    let accs = par_col_chunk_map(view.p, view.ncols as usize, |c0, c1| {
        let mut acc = vec![0.0; n_genes];
        scan_chunk_rows(view, c0, c1, |row, val| step(row, val, &mut acc[row]));
        acc
    });
    reduce_f64_rows(&accs, n_genes)
}

/// Like [`par_row_sums`], also counting how many stored entries each row has.
fn par_row_sums_and_counts(
    view: &CscView<'_>,
    step: &(impl Fn(usize, f64, &mut f64, &mut usize) + Sync),
) -> (Vec<f64>, Vec<usize>) {
    let n_genes = view.nrows as usize;
    let accs = par_col_chunk_map(view.p, view.ncols as usize, |c0, c1| {
        let mut sums = vec![0.0; n_genes];
        let mut counts = vec![0usize; n_genes];
        scan_chunk_rows(view, c0, c1, |row, val| {
            step(row, val, &mut sums[row], &mut counts[row]);
        });
        (sums, counts)
    });
    reduce_f64_usize_rows(&accs, n_genes)
}

fn fast_exp_mean_values(view: &CscView<'_>) -> Vec<f64> {
    let ncols_f = view.ncols as f64;
    par_row_sums(view, &|_, val, sum| {
        *sum += expm1(val);
    })
    .into_iter()
    .map(|sum| log1p(sum / ncols_f))
    .collect()
}

pub fn fast_exp_mean_impl(view: CscView<'_>, _display_progress: bool) -> Doubles {
    Doubles::from_values(fast_exp_mean_values(&view))
}

pub fn sparse_row_var2_impl(view: CscView<'_>, mu: &[f64], _display_progress: bool) -> Doubles {
    let n_genes = view.nrows as usize;
    let n_cells = view.ncols as usize;
    let denom = (n_cells as f64) - 1.0;

    let accs = par_col_chunk_map(view.p, n_cells, |c0, c1| {
        let mut acc = vec![[0.0f64; 2]; n_genes];
        scan_chunk_rows(&view, c0, c1, |row, val| unsafe {
            let diff = val - *mu.get_unchecked(row);
            let slot = acc.get_unchecked_mut(row);
            slot[0] += diff * diff;
            slot[1] += 1.0;
        });
        acc
    });

    let mut out = crate::sparse::doubles_uninit(n_genes);
    if n_genes > 0 {
        let dst = out
            .as_robj_mut()
            .as_real_slice_mut()
            .expect("numeric output");
        for gene_idx in 0..n_genes {
            let mut sum = 0.0;
            let mut nnz = 0.0;
            for acc in &accs {
                sum += acc[gene_idx][0];
                nnz += acc[gene_idx][1];
            }
            let n_zero = (n_cells as f64) - nnz;
            let mu_i = mu[gene_idx];
            dst[gene_idx] = (sum + mu_i * mu_i * n_zero) / denom;
        }
    }
    out
}

fn sparse_row_var_std_values(view: &CscView<'_>, mu: &[f64], sd: &[f64], vmax: f64) -> Vec<f64> {
    let n_genes = view.nrows as usize;
    let n_cells = view.ncols as usize;
    let denom = n_cells as f64 - 1.0;
    let inv_sd: Vec<f64> = sd
        .iter()
        .map(|&s| if s == 0.0 { 0.0 } else { 1.0 / s })
        .collect();

    let accs = par_col_chunk_map(view.p, n_cells, |c0, c1| {
        let mut acc = vec![[0.0f64; 2]; n_genes];
        scan_chunk_rows(view, c0, c1, |row, val| unsafe {
            let inv = *inv_sd.get_unchecked(row);
            if inv == 0.0 {
                return;
            }
            let standardized = ((val - *mu.get_unchecked(row)) * inv).min(vmax);
            let slot = acc.get_unchecked_mut(row);
            slot[0] += standardized * standardized;
            slot[1] += 1.0;
        });
        acc
    });

    (0..n_genes)
        .map(|gene| {
            let inv = inv_sd[gene];
            if inv == 0.0 {
                return 0.0;
            }
            let mut sum = 0.0;
            let mut nnz = 0.0;
            for acc in &accs {
                sum += acc[gene][0];
                nnz += acc[gene][1];
            }
            let n_zero = (n_cells as f64) - nnz;
            let zero = (0.0 - mu[gene]) * inv;
            (sum + zero * zero * n_zero) / denom
        })
        .collect()
}

pub fn sparse_row_var_std_impl(
    view: CscView<'_>,
    mu: &[f64],
    sd: &[f64],
    vmax: f64,
    _display_progress: bool,
) -> Doubles {
    Doubles::from_values(sparse_row_var_std_values(&view, mu, sd, vmax))
}

fn fast_log_vmr_values(view: &CscView<'_>) -> Vec<f64> {
    let nrows = view.nrows as usize;
    let ncols = view.ncols as usize;
    let ncols_f = ncols as f64;
    let denom = ncols_f - 1.0;
    let accs = par_col_chunk_map(view.p, ncols, |c0, c1| {
        let mut acc = vec![[0.0f64; 2]; nrows];
        scan_chunk_rows(view, c0, c1, |row, val| unsafe {
            let e = expm1(val);
            let slot = acc.get_unchecked_mut(row);
            slot[0] += e;
            slot[1] += e * e;
        });
        acc
    });

    (0..nrows)
        .map(|row| {
            let mut sum = 0.0;
            let mut sumsq = 0.0;
            for acc in &accs {
                sum += acc[row][0];
                sumsq += acc[row][1];
            }
            let rm = sum / ncols_f;
            let v = (sumsq - sum * rm) / denom;
            (v / rm).ln()
        })
        .collect()
}

pub fn fast_log_vmr_impl(view: CscView<'_>, _display_progress: bool) -> Doubles {
    Doubles::from_values(fast_log_vmr_values(&view))
}

fn sparse_row_var_values(view: &CscView<'_>) -> Vec<f64> {
    let n_genes = view.nrows as usize;
    let n_cells = view.ncols as usize;
    let n_cells_f = n_cells as f64;
    let denom = n_cells_f - 1.0;
    let accs = par_col_chunk_map(view.p, n_cells, |c0, c1| {
        let mut acc = vec![[0.0f64; 2]; n_genes];
        scan_chunk_rows(view, c0, c1, |row, val| unsafe {
            let slot = acc.get_unchecked_mut(row);
            slot[0] += val;
            slot[1] += val * val;
        });
        acc
    });

    (0..n_genes)
        .map(|row| {
            let mut sum = 0.0;
            let mut sumsq = 0.0;
            for acc in &accs {
                sum += acc[row][0];
                sumsq += acc[row][1];
            }
            ((sumsq - (sum * sum / n_cells_f)) / denom).max(0.0)
        })
        .collect()
}

pub fn sparse_row_var_impl(view: CscView<'_>, _display_progress: bool) -> Doubles {
    Doubles::from_values(sparse_row_var_values(&view))
}

/// One-pass row mean and sample variance (Seurat 5.6 `SparseRowMeanVar`).
pub fn sparse_row_mean_var_into(view: CscView<'_>, means: &mut [f64], vars: &mut [f64]) {
    let n_genes = view.nrows as usize;
    let n_cells = view.ncols as usize;
    debug_assert_eq!(means.len(), n_genes);
    debug_assert_eq!(vars.len(), n_genes);
    let cols_d = n_cells as f64;
    let denom = (n_cells.max(2) - 1) as f64;
    let accs = par_col_chunk_map(view.p, n_cells, |c0, c1| {
        let mut acc = vec![[0.0f64; 2]; n_genes];
        scan_chunk_rows(&view, c0, c1, |row, val| {
            acc[row][0] += val;
            acc[row][1] += val * val;
        });
        acc
    });
    if accs.is_empty() {
        return;
    }
    let finish = |gene: usize, mean: &mut f64, var: &mut f64| {
        let (mut sum, mut sumsq) = (0.0, 0.0);
        for acc in &accs {
            sum += acc[gene][0];
            sumsq += acc[gene][1];
        }
        *mean = if n_cells == 0 { 0.0 } else { sum / cols_d };
        *var = (sumsq - (sum * sum / cols_d)) / denom;
    };
    if accs.len() == 1 || n_genes < 64 {
        for gene in 0..n_genes {
            finish(gene, &mut means[gene], &mut vars[gene]);
        }
        return;
    }
    let chunk = n_genes.div_ceil(accs.len()).max(1);
    means
        .par_chunks_mut(chunk)
        .zip(vars.par_chunks_mut(chunk))
        .enumerate()
        .for_each(|(b, (mean_out, var_out))| {
            let g0 = b * chunk;
            for (j, (mean, var)) in mean_out.iter_mut().zip(var_out.iter_mut()).enumerate() {
                finish(g0 + j, mean, var);
            }
        });
}

pub fn sparse_row_mean_var_impl(view: CscView<'_>) -> (Vec<f64>, Vec<f64>) {
    let n_genes = view.nrows as usize;
    let mut means = vec![0.0; n_genes];
    let mut vars = vec![0.0; n_genes];
    sparse_row_mean_var_into(view, &mut means, &mut vars);
    (means, vars)
}

/// One-pass mean/variance matching `SparseRowMeanVarLegacy` (Seurat 5.6).
/// Since explicit zeros contribute `(0 - mean)^2 = mean^2` just like implicit zeros,
/// `sum((x_i - mean)^2) + (n_cells - nnz) * mean^2 == sum(x_i^2) - n_cells * mean^2`.
pub fn sparse_row_mean_var_legacy_impl(view: CscView<'_>) -> (Vec<f64>, Vec<f64>) {
    sparse_row_mean_var_impl(view)
}

/// Clipped standardized variances for a 0-based row subset (`SparseRowVarStdLegacyRows`).
pub fn sparse_row_var_std_legacy_rows_impl(
    view: CscView<'_>,
    mu: &[f64],
    sd: &[f64],
    vmax: f64,
    rows_use: &[i32],
) -> Vec<f64> {
    let n_genes = view.nrows as usize;
    let n_cells = view.ncols as usize;
    let n_use = rows_use.len();
    let mut row_map = vec![-1i32; n_genes];
    for (j, &row) in rows_use.iter().enumerate() {
        if row >= 0 {
            let row = row as usize;
            if row < n_genes {
                row_map[row] = j as i32;
            }
        }
    }
    let denom = (n_cells.max(2) - 1) as f64;
    let (sums, nnz) = {
        let accs = par_col_chunk_map(view.p, n_cells, |c0, c1| {
            let mut sums = vec![0.0; n_use];
            let mut nnz = vec![0usize; n_use];
            scan_chunk_rows(&view, c0, c1, |src, val| {
                let j = row_map[src];
                if j < 0 {
                    return;
                }
                let j = j as usize;
                if sd[src] == 0.0 || !sd[src].is_finite() {
                    return;
                }
                let standardized = ((val - mu[src]) / sd[src]).min(vmax);
                sums[j] += standardized * standardized;
                nnz[j] += 1;
            });
            (sums, nnz)
        });
        reduce_f64_usize_rows(&accs, n_use)
    };

    (0..n_use)
        .map(|j| {
            let src = rows_use[j];
            if src < 0 {
                return 0.0;
            }
            let src = src as usize;
            if src >= n_genes || sd[src] == 0.0 || !sd[src].is_finite() {
                return 0.0;
            }
            let zero = (0.0 - mu[src]) / sd[src];
            (sums[j] + zero * zero * (n_cells - nnz[j]) as f64) / denom
        })
        .collect()
}

pub fn replace_cols_impl(
    mat: CscView<'_>,
    col_idx: &[i32],
    replacement: CscView<'_>,
) -> extendr_api::Result<Robj> {
    let ncols = mat.ncols as usize;
    // Last duplicate index wins, matching sequential column assignment.
    let mut which = vec![-1i32; ncols];
    for (rep_idx, &col) in col_idx.iter().enumerate() {
        if col >= 0 {
            let col = col as usize;
            if col < ncols {
                which[col] = rep_idx as i32;
            }
        }
    }

    let mut nnz = 0usize;
    for col in 0..ncols {
        let (p, src_col) = if which[col] >= 0 {
            (replacement.p, which[col] as usize)
        } else {
            (mat.p, col)
        };
        nnz += (p[src_col + 1] - p[src_col]) as usize;
    }

    build_dgcmatrix(mat.nrows, mat.ncols, nnz, |x, i_out, p_out| {
        let mut dest = 0usize;
        for col in 0..ncols {
            p_out[col] = dest as i32;
            let (src_i, src_x, start, end) = if which[col] >= 0 {
                let rep = which[col] as usize;
                let start = replacement.p[rep] as usize;
                let end = replacement.p[rep + 1] as usize;
                (replacement.i, replacement.x, start, end)
            } else {
                let start = mat.p[col] as usize;
                let end = mat.p[col + 1] as usize;
                (mat.i, mat.x, start, end)
            };
            let n = end - start;
            i_out[dest..dest + n].copy_from_slice(&src_i[start..end]);
            x[dest..dest + n].copy_from_slice(&src_x[start..end]);
            dest += n;
        }
        p_out[ncols] = dest as i32;
    })
}

fn fill_neighbor_matrices(
    csr: &sprs::CsMat<f64>,
    n_neighbors: usize,
    nn_idx: &mut [f64],
    nn_dist: &mut [f64],
) -> Result<(), String> {
    let nrows = csr.rows();
    debug_assert_eq!(nn_idx.len(), nrows * n_neighbors);
    debug_assert_eq!(nn_dist.len(), nrows * n_neighbors);
    for (k, row) in csr.outer_iterator().enumerate() {
        if row.nnz() != n_neighbors {
            return Err(format!(
                "Not all cells have an equal number of neighbors \
                 (row 1 has {n_neighbors}, row {} has {}).",
                k + 1,
                row.nnz()
            ));
        }

        let row_idx = row.indices();
        let row_dist = row.data();
        let mut order: Vec<usize> = (0..row_dist.len()).collect();
        order.sort_by(|&a, &b| {
            row_dist[a]
                .partial_cmp(&row_dist[b])
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        for (i, &ord) in order.iter().enumerate() {
            nn_idx[k + i * nrows] = (row_idx[ord] + 1) as f64;
            nn_dist[k + i * nrows] = row_dist[ord];
        }
    }
    Ok(())
}

fn graph_to_neighbor_from_view(
    view: CscView<'_>,
) -> Result<(usize, usize, Vec<(i32, f64)>), String> {
    let nrows = view.nrows as usize;
    let ncols = view.ncols as usize;
    if nrows == 0 {
        return Ok((0, 0, Vec::new()));
    }

    let mut row_counts = vec![0usize; nrows];
    for &r in view.i {
        row_counts[r as usize] += 1;
    }
    let n_neighbors = row_counts[0];
    for (k, &c) in row_counts.iter().enumerate() {
        if c != n_neighbors {
            return Err(format!(
                "GraphToNeighborHelper requires every row to have the same number of neighbors; row {} has {}, expected {}",
                k + 1,
                c,
                n_neighbors
            ));
        }
    }
    if n_neighbors == 0 {
        return Ok((nrows, 0, Vec::new()));
    }

    let mut row_entries = vec![(0i32, 0.0f64); nrows * n_neighbors];
    let mut row_next: Vec<usize> = (0..nrows).map(|r| r * n_neighbors).collect();
    for col in 0..ncols {
        let start = view.p[col] as usize;
        let end = view.p[col + 1] as usize;
        let col_i32 = (col + 1) as i32;
        for idx in start..end {
            let row = unsafe { *view.i.get_unchecked(idx) as usize };
            let pos = unsafe {
                let p = row_next.get_unchecked_mut(row);
                let cur = *p;
                *p = cur + 1;
                cur
            };
            unsafe {
                *row_entries.get_unchecked_mut(pos) = (col_i32, *view.x.get_unchecked(idx));
            }
        }
    }

    // Stable sort preserves ascending column order on distance ties.
    row_entries
        .par_chunks_mut(n_neighbors)
        .for_each(|row| {
            row.sort_by(|a, b| {
                a.1.partial_cmp(&b.1)
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
        });

    Ok((nrows, n_neighbors, row_entries))
}

/// Per-row neighbor lists of a graph (cells x cells), ordered by increasing
/// distance. Row `k` of the outputs holds the 1-based column indices and
/// values of row `k` of `mat`, as in Seurat's `GraphToNeighborHelper`.
pub fn graph_to_neighbor_lists(mat: &CscSlots) -> Result<(usize, Vec<f64>, Vec<f64>), String> {
    let (nrows, n_neighbors, row_entries) = graph_to_neighbor_from_view(mat.as_view())?;
    let mut nn_idx = vec![0.0; nrows * n_neighbors];
    let mut nn_dist = vec![0.0; nrows * n_neighbors];
    for row in 0..nrows {
        let base = row * n_neighbors;
        for j in 0..n_neighbors {
            let (col_1based, dist) = row_entries[base + j];
            nn_idx[row + j * nrows] = col_1based as f64;
            nn_dist[row + j * nrows] = dist;
        }
    }
    Ok((n_neighbors, nn_idx, nn_dist))
}

pub fn graph_to_neighbor_helper_impl(view: CscView<'_>) -> extendr_api::Result<Robj> {
    let (nrows, n_neighbors, row_entries) =
        graph_to_neighbor_from_view(view).map_err(extendr_api::Error::Other)?;
    let nn_idx = rmatrix_with_data(nrows, n_neighbors, |idx_s| {
        for j in 0..n_neighbors {
            let col_off = j * nrows;
            for row in 0..nrows {
                let col_1based = unsafe { row_entries.get_unchecked(row * n_neighbors + j).0 };
                unsafe {
                    *idx_s.get_unchecked_mut(col_off + row) = col_1based as f64;
                }
            }
        }
    });
    let nn_dist = rmatrix_with_data(nrows, n_neighbors, |dist_s| {
        for j in 0..n_neighbors {
            let col_off = j * nrows;
            for row in 0..nrows {
                let dist = unsafe { row_entries.get_unchecked(row * n_neighbors + j).1 };
                unsafe {
                    *dist_s.get_unchecked_mut(col_off + row) = dist;
                }
            }
        }
    });

    Ok(Robj::from(List::from_values([
        Robj::from(nn_idx),
        Robj::from(nn_dist),
    ])))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sparse::CscSlots;

    fn toy_csc() -> CscSlots {
        CscSlots {
            x: vec![1.0, 2.0, 3.0],
            i: vec![0, 2, 1],
            p: vec![0, 1, 2, 3],
            nrows: 3,
            ncols: 3,
        }
    }

    fn toy_view<'a>(mat: &'a CscSlots) -> CscView<'a> {
        CscView {
            x: &mat.x,
            i: &mat.i,
            p: &mat.p,
            nrows: mat.nrows,
            ncols: mat.ncols,
        }
    }

    #[test]
    fn log_norm_scales_columns() {
        let mut mat = toy_csc();
        log_norm_owned_impl(&mut mat, 10_000, false);
        assert!(mat.x.iter().all(|v| v.is_finite() && *v >= 0.0));
        // One nonzero per column: log1p(value / value * 10000) = log1p(10000).
        let expected = 10_000f64.ln_1p();
        for value in &mat.x {
            assert!((value - expected).abs() < 1e-12);
        }
    }

    #[test]
    fn log_norm_fuses_sum_and_matches_two_pass() {
        let x_in = vec![1.0, 3.0, 2.0, 4.0];
        let p = vec![0, 2, 4];
        let mut two_pass = x_in.clone();
        let sums = [1.0 + 3.0, 2.0 + 4.0];
        for col in 0..2 {
            for idx in p[col] as usize..p[col + 1] as usize {
                two_pass[idx] = (two_pass[idx] / sums[col] * 10_000.0_f64).ln_1p();
            }
        }
        let mut fused = vec![0.0; x_in.len()];
        log_norm_impl(&x_in, &mut fused, &p, 2, 10_000);
        for (got, expected) in fused.iter().zip(two_pass) {
            assert!((got - expected).abs() < 1e-15);
        }
    }

    #[test]
    fn log_norm_lut_and_parallel_match_reference_across_edge_cases() {
        // Build 120 columns (> 16,384 nnz total to exercise parallel + LUT paths)
        // mixing small integers 1..=32, large integers > 32, fractional floats,
        // and empty columns.
        let mut x_in = Vec::new();
        let mut p = vec![0i32];
        let mut state: u64 = 12345;
        let next_u64 = |s: &mut u64| {
            *s = s
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            *s >> 33
        };
        let ncols = 120usize;
        for col in 0..ncols {
            if col % 29 == 0 {
                p.push(x_in.len() as i32);
                continue;
            }
            let len = if col % 7 == 0 { 5 } else { 180 };
            for k in 0..len {
                let r = next_u64(&mut state);
                let val = match (col + k) % 5 {
                    0 | 1 | 2 => ((r % 32) + 1) as f64,      // hits 1..=32 LUT
                    3 => ((r % 200) + 33) as f64,            // integer > 32
                    _ => ((r % 10_000) as f64 / 997.0) + 0.1, // fractional
                };
                x_in.push(val);
            }
            p.push(x_in.len() as i32);
        }
        assert!(x_in.len() > 16_384);

        let scale = 10_000;
        let mut got = vec![f64::NAN; x_in.len()];
        log_norm_impl(&x_in, &mut got, &p, ncols, scale);

        let mut max_abs = 0.0f64;
        let mut max_rel = 0.0f64;
        for col in 0..ncols {
            let s = p[col] as usize;
            let e = p[col + 1] as usize;
            let col_sum: f64 = x_in[s..e].iter().sum();
            for idx in s..e {
                let want = (x_in[idx] / col_sum * scale as f64).ln_1p();
                let abs_err = (got[idx] - want).abs();
                let rel_err = abs_err / want.abs().max(1e-8);
                max_abs = max_abs.max(abs_err);
                max_rel = max_rel.max(rel_err);
            }
        }
        assert!(max_abs <= 1e-13, "max_abs={max_abs:.3e} exceeded 1e-13");
        assert!(max_rel <= 1e-13, "max_rel={max_rel:.3e} exceeded 1e-13");
    }

    #[test]
    fn graph_to_neighbor_lists_reads_rows_sorted_by_distance() {
        // Asymmetric 3x3 graph, dense row-major:
        //   row 0: [0.0, 0.5, 0.2]
        //   row 1: [0.9, 0.0, 0.1]
        //   row 2: [0.3, 0.4, 0.0]
        let mat = CscSlots {
            x: vec![0.9, 0.3, 0.5, 0.4, 0.2, 0.1],
            i: vec![1, 2, 0, 2, 0, 1],
            p: vec![0, 2, 4, 6],
            nrows: 3,
            ncols: 3,
        };
        let (k, idx, dist) = graph_to_neighbor_lists(&mat).unwrap();
        assert_eq!(k, 2);
        // Column-major 3 x 2 outputs.
        assert_eq!(idx, vec![3.0, 3.0, 1.0, 2.0, 1.0, 2.0]);
        assert_eq!(dist, vec![0.2, 0.1, 0.3, 0.5, 0.9, 0.4]);
    }

    #[test]
    fn graph_to_neighbor_lists_rejects_ragged_rows() {
        let mat = CscSlots {
            x: vec![1.0, 1.0, 1.0],
            i: vec![1, 0, 1],
            p: vec![0, 1, 3],
            nrows: 2,
            ncols: 2,
        };
        assert!(graph_to_neighbor_lists(&mat).is_err());
    }

    /// Sequential column scan of the C++ formulas, used as the reference.
    fn reference_stats(mat: &CscSlots) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        let n_genes = mat.nrows as usize;
        let n_cells = mat.ncols as usize;
        let n_cells_f = n_cells as f64;
        let mut exp_sum = vec![0.0; n_genes];
        let mut raw_sum = vec![0.0; n_genes];
        let mut nnz = vec![0usize; n_genes];
        for col in 0..n_cells {
            for idx in mat.p[col] as usize..mat.p[col + 1] as usize {
                let row = mat.i[idx] as usize;
                let val = mat.x[idx];
                exp_sum[row] += val.exp_m1();
                raw_sum[row] += val;
                nnz[row] += 1;
            }
        }
        let exp_mean: Vec<f64> = exp_sum
            .iter()
            .map(|sum| (sum / n_cells_f).ln_1p())
            .collect();
        let rm: Vec<f64> = raw_sum.iter().map(|sum| sum / n_cells_f).collect();
        let exp_rm: Vec<f64> = exp_sum.iter().map(|sum| sum / n_cells_f).collect();
        let mut var = vec![0.0; n_genes];
        let mut vmr = vec![0.0; n_genes];
        let mut std_var = vec![0.0; n_genes];
        let mu = [0.5, 1.0];
        let sd = [2.0, 0.0];
        let vmax = 0.5;
        for col in 0..n_cells {
            for idx in mat.p[col] as usize..mat.p[col + 1] as usize {
                let row = mat.i[idx] as usize;
                let val = mat.x[idx];
                let d = val - rm[row];
                var[row] += d * d;
                let e = val.exp_m1() - exp_rm[row];
                vmr[row] += e * e;
                if sd[row] != 0.0 {
                    let standardized = ((val - mu[row]) / sd[row]).min(vmax);
                    std_var[row] += standardized * standardized;
                }
            }
        }
        for row in 0..n_genes {
            let n_zero = n_cells - nnz[row];
            var[row] = (var[row] + n_zero as f64 * rm[row] * rm[row]) / (n_cells_f - 1.0);
            let v = (vmr[row] + n_zero as f64 * exp_rm[row] * exp_rm[row]) / (n_cells_f - 1.0);
            vmr[row] = (v / exp_rm[row]).ln();
            if sd[row] == 0.0 {
                std_var[row] = 0.0;
            } else {
                let zero = (0.0 - mu[row]) / sd[row];
                std_var[row] = (std_var[row] + zero * zero * n_zero as f64) / (n_cells_f - 1.0);
            }
        }
        (exp_mean, var, vmr, std_var)
    }

    #[test]
    fn row_stats_match_column_scan_formula() {
        // row 0: 1, 0, 3, 0    row 1: 0, 4, 0, 0
        let mat = CscSlots {
            x: vec![1.0, 4.0, 3.0],
            i: vec![0, 1, 0],
            p: vec![0, 1, 2, 3, 3],
            nrows: 2,
            ncols: 4,
        };
        let view = toy_view(&mat);
        let (exp_mean, var, vmr, std_var) = reference_stats(&mat);
        let got_exp = fast_exp_mean_values(&view);
        let got_var = sparse_row_var_values(&view);
        let got_vmr = fast_log_vmr_values(&view);
        let got_std = sparse_row_var_std_values(&view, &[0.5, 1.0], &[2.0, 0.0], 0.5);
        for (got, expected) in [
            (&got_exp, &exp_mean),
            (&got_var, &var),
            (&got_vmr, &vmr),
            (&got_std, &std_var),
        ] {
            assert_eq!(got.len(), expected.len());
            for (g, e) in got.iter().zip(expected) {
                if e.is_nan() {
                    assert!(g.is_nan());
                } else {
                    assert!((g - e).abs() <= 1e-12, "{g} vs {e}");
                }
            }
        }
        // sd == 0 leaves that row at 0, including when the row has nonzeros.
        assert_eq!(got_std[1], 0.0);
    }

    #[test]
    fn sparse_row_mean_var_matches_serial_scan() {
        // Integer counts: sums are order-independent, so chunked == serial bits.
        let mat = CscSlots {
            x: vec![1.0, 4.0, 3.0, 2.0, 5.0],
            i: vec![0, 1, 0, 2, 1],
            p: vec![0, 1, 2, 4, 5, 5],
            nrows: 3,
            ncols: 5,
        };
        let view = toy_view(&mat);
        let (means, vars) = sparse_row_mean_var_impl(view);
        let mut serial_sum = vec![0.0; 3];
        let mut serial_sq = vec![0.0; 3];
        for (&row, &val) in mat.i.iter().zip(&mat.x) {
            serial_sum[row as usize] += val;
            serial_sq[row as usize] += val * val;
        }
        let cols = 5.0;
        let denom = 4.0;
        for g in 0..3 {
            let expected_mean = serial_sum[g] / cols;
            let expected_var = (serial_sq[g] - serial_sum[g] * serial_sum[g] / cols) / denom;
            assert_eq!(means[g].to_bits(), expected_mean.to_bits());
            assert_eq!(vars[g].to_bits(), expected_var.to_bits());
        }
    }

    #[test]
    fn fast_sparse_row_scale_computes_finite_stats() {
        let mat = toy_csc();
        let view = toy_view(&mat);
        let row_index = RowIndex::from_csc_view(&view);
        let (mean, sdev) = gene_mean_sdev(&view, &row_index, 0, 3, true, true);
        assert!(mean.is_finite() && sdev.is_finite() && sdev > 0.0);
    }
}
