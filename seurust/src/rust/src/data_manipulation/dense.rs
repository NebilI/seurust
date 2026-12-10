use crate::sparse::rmatrix_with_data;
use extendr_api::prelude::*;
use rayon::prelude::*;

#[inline]
fn standardize_column(col: &[f64], out_col: &mut [f64]) {
    let nrows = col.len();
    if nrows == 0 {
        return;
    }
    let mut s0 = 0.0;
    let mut s1 = 0.0;
    let mut s2 = 0.0;
    let mut s3 = 0.0;
    let mut chunks = col.chunks_exact(4);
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
    let col_mean = ((s0 + s1) + (s2 + s3) + rem) / nrows as f64;

    let mut q0 = 0.0;
    let mut q1 = 0.0;
    let mut q2 = 0.0;
    let mut q3 = 0.0;
    let mut chunks = col.chunks_exact(4);
    for c in chunks.by_ref() {
        let d0 = c[0] - col_mean;
        let d1 = c[1] - col_mean;
        let d2 = c[2] - col_mean;
        let d3 = c[3] - col_mean;
        q0 += d0 * d0;
        q1 += d1 * d1;
        q2 += d2 * d2;
        q3 += d3 * d3;
    }
    let mut qrem = 0.0;
    for &v in chunks.remainder() {
        let d = v - col_mean;
        qrem += d * d;
    }
    let col_sdev = (((q0 + q1) + (q2 + q3) + qrem) / (nrows as f64 - 1.0)).sqrt();
    let inv_sdev = 1.0 / col_sdev;
    for (dest, &v) in out_col.iter_mut().zip(col) {
        *dest = (v - col_mean) * inv_sdev;
    }
}

pub fn standardize_impl(mat: &RMatrix<f64>, _display_progress: bool) -> RMatrix<f64> {
    let nrows = mat.nrows();
    let ncols = mat.ncols();
    let values = mat.data();
    rmatrix_with_data(nrows, ncols, |out| {
        if nrows == 0 || ncols == 0 {
            return;
        }
        if nrows * ncols < 32_768 || ncols < 2 {
            for c in 0..ncols {
                let start = c * nrows;
                standardize_column(&values[start..start + nrows], &mut out[start..start + nrows]);
            }
            return;
        }
        let n_threads = rayon::current_num_threads().min(ncols).max(1);
        let cols_per_chunk = ncols.div_ceil(n_threads);
        out.par_chunks_mut(cols_per_chunk * nrows)
            .enumerate()
            .for_each(|(chunk_idx, out_chunk)| {
                let c0 = chunk_idx * cols_per_chunk;
                let chunk_cols = out_chunk.len() / nrows;
                for local_c in 0..chunk_cols {
                    let start = (c0 + local_c) * nrows;
                    let out_start = local_c * nrows;
                    standardize_column(
                        &values[start..start + nrows],
                        &mut out_chunk[out_start..out_start + nrows],
                    );
                }
            });
    })
}

/// Column-major centered copy of `values` (nrows x ncols) in a single parallel pass.
fn column_major_copy(values: &[f64], nrows: usize, ncols: usize, center: bool) -> Vec<f64> {
    if !center || nrows == 0 {
        return values.to_vec();
    }
    let len = nrows * ncols;
    let mut out = Vec::with_capacity(len);
    #[allow(clippy::uninit_vec)]
    unsafe {
        out.set_len(len);
    }
    let inv_n = 1.0 / nrows as f64;
    out.par_chunks_mut(nrows)
        .enumerate()
        .for_each(|(c, out_col)| {
            let in_col = &values[c * nrows..(c + 1) * nrows];
            let mean = in_col.iter().sum::<f64>() * inv_n;
            for (dst, &src) in out_col.iter_mut().zip(in_col.iter()) {
                *dst = src - mean;
            }
        });
    out
}

/// Width of the output column blocks handed to each rayon task.
fn gemm_block_width(ncols_out: usize) -> usize {
    let tasks = rayon::current_num_threads().max(1) * 4;
    ncols_out.div_ceil(tasks).max(32)
}

/// out (m x ncols_b, column-major, leading dim m) = a^T * b[:, cols], where
/// `a` is n x m and `b` is n x ncols_b, both column-major. Only the first
/// `rows_needed(block_start, block_end)` rows of each output block are computed.
fn crossprod_blocks(
    a: &[f64],
    b: &[f64],
    n: usize,
    m: usize,
    ncols_b: usize,
    out: &mut [f64],
    rows_needed: impl Fn(usize, usize) -> usize + Sync,
) {
    if m == 0 || ncols_b == 0 {
        return;
    }
    let block = gemm_block_width(ncols_b);
    out.par_chunks_mut(m * block)
        .enumerate()
        .for_each(|(blk, out_block)| {
            let j0 = blk * block;
            let width = out_block.len() / m;
            let rows = rows_needed(j0, j0 + width).min(m);
            if n == 0 {
                out_block.fill(0.0);
                return;
            }
            // SAFETY: all pointers and strides describe in-bounds column-major
            // buffers: a^T is (rows x n) with row stride n, b[:, j0..] is
            // (n x width) with column stride n, and out_block is (rows x width)
            // with column stride m.
            unsafe {
                matrixmultiply::dgemm(
                    rows,
                    n,
                    width,
                    1.0,
                    a.as_ptr(),
                    n as isize,
                    1,
                    b.as_ptr().add(j0 * n),
                    1,
                    n as isize,
                    0.0,
                    out_block.as_mut_ptr(),
                    1,
                    m as isize,
                );
            }
        });
}

pub fn fast_cov_impl(mat: &RMatrix<f64>, center: bool) -> RMatrix<f64> {
    let n = mat.nrows();
    let p = mat.ncols();
    let denom = n as f64 - 1.0;
    if p == 0 {
        return RMatrix::<f64>::new(0, 0);
    }
    let centered;
    let src: &[f64] = if center {
        centered = column_major_copy(mat.data(), n, p, true);
        &centered
    } else {
        mat.data()
    };

    rmatrix_with_data(p, p, |cov| {
        #[cfg(feature = "r-lapack")]
        {
            use std::os::raw::c_char;
            extern "C" {
                fn dsyrk_(
                    uplo: *const c_char,
                    trans: *const c_char,
                    n: *const i32,
                    k: *const i32,
                    alpha: *const f64,
                    a: *const f64,
                    lda: *const i32,
                    beta: *const f64,
                    c: *mut f64,
                    ldc: *const i32,
                );
            }
            if n == 0 {
                cov.fill(0.0);
            } else {
                let uplo = b"U\0".as_ptr() as *const c_char;
                let trans = b"T\0".as_ptr() as *const c_char;
                let p_i = p as i32;
                let n_i = n as i32;
                let alpha = 1.0 / denom;
                let beta = 0.0;
                unsafe {
                    dsyrk_(
                        uplo,
                        trans,
                        &p_i,
                        &n_i,
                        &alpha,
                        src.as_ptr(),
                        &n_i,
                        &beta,
                        cov.as_mut_ptr(),
                        &p_i,
                    );
                }
                for j in 0..p {
                    for i in 0..j {
                        cov[j + i * p] = cov[i + j * p];
                    }
                }
            }
        }
        #[cfg(not(feature = "r-lapack"))]
        {
            crossprod_blocks(src, src, n, p, p, cov, |_, j1| j1);
            for j in 0..p {
                for i in 0..=j {
                    let v = cov[i + j * p] / denom;
                    cov[i + j * p] = v;
                    cov[j + i * p] = v;
                }
            }
        }
    })
}

pub fn fast_cov_mats_impl(
    mat1: &RMatrix<f64>,
    mat2: &RMatrix<f64>,
    center: bool,
) -> extendr_api::Result<RMatrix<f64>> {
    let n = mat1.nrows();
    if mat2.nrows() != n {
        return Err(extendr_api::Error::Other(format!(
            "FastCovMats: mat1 has {n} rows but mat2 has {}.",
            mat2.nrows()
        )));
    }
    let p1 = mat1.ncols();
    let p2 = mat2.ncols();
    let denom = n as f64 - 1.0;

    let c1;
    let c2;
    let (s1, s2): (&[f64], &[f64]) = if center {
        c1 = column_major_copy(mat1.data(), n, p1, true);
        c2 = column_major_copy(mat2.data(), n, p2, true);
        (&c1, &c2)
    } else {
        (mat1.data(), mat2.data())
    };

    let out = rmatrix_with_data(p1, p2, |cov| {
        if p1 == 0 || p2 == 0 {
            return;
        }
        crossprod_blocks(s1, s2, n, p1, p2, cov, |_, _| p1);
        let inv_denom = 1.0 / denom;
        for v in cov.iter_mut() {
            *v *= inv_denom;
        }
    });
    Ok(out)
}

pub fn fast_rbind_impl(
    mat1: &RMatrix<f64>,
    mat2: &RMatrix<f64>,
) -> extendr_api::Result<RMatrix<f64>> {
    let ncols = mat1.ncols();
    if mat2.ncols() != ncols {
        return Err(extendr_api::Error::Other(format!(
            "FastRBind: mat1 has {ncols} columns but mat2 has {}.",
            mat2.ncols()
        )));
    }
    let n1 = mat1.nrows();
    let n2 = mat2.nrows();
    let n = n1 + n2;
    let a = mat1.data();
    let b = mat2.data();

    let out = rmatrix_with_data(n, ncols, |data| {
        if n == 0 || ncols == 0 {
            return;
        }
        if n.saturating_mul(ncols) >= 2_000_000 {
            let cols_per_chunk = (ncols / (rayon::current_num_threads() * 4).max(1)).max(16);
            data.par_chunks_mut(n * cols_per_chunk)
                .enumerate()
                .for_each(|(chunk_idx, chunk)| {
                    let c0 = chunk_idx * cols_per_chunk;
                    let chunk_cols = chunk.len() / n;
                    for offset in 0..chunk_cols {
                        let c = c0 + offset;
                        let col = &mut chunk[offset * n..(offset + 1) * n];
                        col[..n1].copy_from_slice(&a[c * n1..(c + 1) * n1]);
                        col[n1..].copy_from_slice(&b[c * n2..(c + 1) * n2]);
                    }
                });
        } else {
            for c in 0..ncols {
                let col = &mut data[c * n..(c + 1) * n];
                col[..n1].copy_from_slice(&a[c * n1..(c + 1) * n1]);
                col[n1..].copy_from_slice(&b[c * n2..(c + 1) * n2]);
            }
        }
    });
    Ok(out)
}

fn scale_clip(value: f64, scale_max: f64) -> f64 {
    if value > scale_max {
        scale_max
    } else {
        value
    }
}

/// Dense row scaling with an optional 0-based feature subset (Seurat 5.6).
pub fn fast_dense_row_scale_impl(
    mat: &RMatrix<f64>,
    features: &[i32],
    scale: bool,
    center: bool,
    scale_max: f64,
    _display_progress: bool,
) -> RMatrix<f64> {
    let full_rows = mat.nrows();
    let cols = mat.ncols();
    let values = mat.data();
    let all_features = features.is_empty();
    let (n_sel, sel): (usize, Vec<usize>) = if all_features {
        (full_rows, Vec::new())
    } else {
        (
            features.len(),
            features.iter().map(|&r| r.max(0) as usize).collect(),
        )
    };

    let n_chunks = (rayon::current_num_threads() * 2)
        .clamp(1, 32)
        .min(cols.max(1));
    let col_chunk = cols.div_ceil(n_chunks).max(1);
    let accs: Vec<Vec<[f64; 2]>> = (0..n_chunks)
        .into_par_iter()
        .filter_map(|c| {
            let c0 = c * col_chunk;
            let c1 = (c0 + col_chunk).min(cols);
            if c0 >= c1 {
                return None;
            }
            let mut acc = vec![[0.0f64; 2]; n_sel];
            if all_features {
                for col in c0..c1 {
                    let col_slice = &values[col * full_rows..(col + 1) * full_rows];
                    for row in 0..n_sel {
                        let value = unsafe { *col_slice.get_unchecked(row) };
                        let slot = unsafe { acc.get_unchecked_mut(row) };
                        slot[0] += value;
                        slot[1] += value * value;
                    }
                }
            } else {
                for col in c0..c1 {
                    let col_ptr = col * full_rows;
                    for row in 0..n_sel {
                        let value =
                            unsafe { *values.get_unchecked(col_ptr + *sel.get_unchecked(row)) };
                        let slot = unsafe { acc.get_unchecked_mut(row) };
                        slot[0] += value;
                        slot[1] += value * value;
                    }
                }
            }
            Some(acc)
        })
        .collect();

    let clip = scale_max.is_finite();
    let cols_d = cols as f64;
    let denom = (cols.max(2) - 1) as f64;
    let mut mu = vec![0.0; n_sel];
    let mut inv_sigma = vec![0.0; n_sel];
    let mut valid = vec![false; n_sel];
    for row in 0..n_sel {
        let mut sum = 0.0;
        let mut sq_sum = 0.0;
        for acc in &accs {
            sum += acc[row][0];
            sq_sum += acc[row][1];
        }
        let mean = if cols == 0 { 0.0 } else { sum / cols_d };
        mu[row] = if center { mean } else { 0.0 };
        let sigma = if scale {
            let numerator = if center {
                sq_sum - (sum * sum / cols_d)
            } else {
                sq_sum
            };
            (numerator / denom).sqrt()
        } else {
            1.0
        };
        if sigma > 0.0 && sigma.is_finite() {
            valid[row] = true;
            inv_sigma[row] = 1.0 / sigma;
        }
    }

    let cols_per_chunk = (cols / (rayon::current_num_threads() * 4).max(1)).max(16);
    rmatrix_with_data(n_sel, cols, |out| {
        if n_sel == 0 || cols == 0 {
            return;
        }
        out.par_chunks_mut(n_sel * cols_per_chunk)
            .enumerate()
            .for_each(|(chunk_idx, chunk)| {
                let c0 = chunk_idx * cols_per_chunk;
                let chunk_cols = chunk.len() / n_sel;
                for offset in 0..chunk_cols {
                    let col = c0 + offset;
                    let col_ptr = col * full_rows;
                    let out_col = &mut chunk[offset * n_sel..(offset + 1) * n_sel];
                    if all_features {
                        let src = &values[col_ptr..col_ptr + n_sel];
                        for row in 0..n_sel {
                            if unsafe { *valid.get_unchecked(row) } {
                                let mut value = (unsafe { *src.get_unchecked(row) }
                                    - unsafe { *mu.get_unchecked(row) })
                                    * unsafe { *inv_sigma.get_unchecked(row) };
                                if clip {
                                    value = scale_clip(value, scale_max);
                                }
                                unsafe {
                                    *out_col.get_unchecked_mut(row) = value;
                                }
                            } else {
                                unsafe {
                                    *out_col.get_unchecked_mut(row) = 0.0;
                                }
                            }
                        }
                    } else {
                        for row in 0..n_sel {
                            if unsafe { *valid.get_unchecked(row) } {
                                let src_val = unsafe {
                                    *values.get_unchecked(col_ptr + *sel.get_unchecked(row))
                                };
                                let mut value = (src_val - unsafe { *mu.get_unchecked(row) })
                                    * unsafe { *inv_sigma.get_unchecked(row) };
                                if clip {
                                    value = scale_clip(value, scale_max);
                                }
                                unsafe {
                                    *out_col.get_unchecked_mut(row) = value;
                                }
                            } else {
                                unsafe {
                                    *out_col.get_unchecked_mut(row) = 0.0;
                                }
                            }
                        }
                    }
                }
            });
    })
}

pub fn row_var_impl(mat: &RMatrix<f64>) -> Doubles {
    let nrows = mat.nrows();
    let ncols = mat.ncols();
    let values = mat.data();
    let denom = ncols as f64 - 1.0;

    let out: Vec<f64> = (0..nrows)
        .into_par_iter()
        .map(|r| {
            let row_mean = if ncols == 0 {
                0.0
            } else {
                (0..ncols).map(|c| values[r + c * nrows]).sum::<f64>() / ncols as f64
            };
            (0..ncols)
                .map(|c| {
                    let d = values[r + c * nrows] - row_mean;
                    d * d
                })
                .sum::<f64>()
                / denom
        })
        .collect();

    Doubles::from_values(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive_crossprod(a: &[f64], b: &[f64], n: usize, m: usize, q: usize) -> Vec<f64> {
        let mut out = vec![0.0; m * q];
        for j in 0..q {
            for i in 0..m {
                out[i + j * m] = (0..n).map(|k| a[k + i * n] * b[k + j * n]).sum();
            }
        }
        out
    }

    fn patterned(len: usize, seed: u64) -> Vec<f64> {
        let mut state = seed;
        (0..len)
            .map(|_| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1);
                ((state >> 11) as f64 / (1u64 << 53) as f64) - 0.5
            })
            .collect()
    }

    #[test]
    fn crossprod_blocks_matches_naive_product() {
        let (n, m, q) = (37, 70, 101);
        let a = patterned(n * m, 3);
        let b = patterned(n * q, 5);
        let mut out = vec![0.0; m * q];
        crossprod_blocks(&a, &b, n, m, q, &mut out, |_, _| m);
        let expected = naive_crossprod(&a, &b, n, m, q);
        for (g, e) in out.iter().zip(expected.iter()) {
            assert!((g - e).abs() < 1e-12, "{g} vs {e}");
        }
    }

    #[test]
    fn crossprod_blocks_upper_triangle_is_exact_where_computed() {
        let (n, p) = (25, 90);
        let a = patterned(n * p, 11);
        let mut out = vec![0.0; p * p];
        crossprod_blocks(&a, &a, n, p, p, &mut out, |_, j1| j1);
        let expected = naive_crossprod(&a, &a, n, p, p);
        for j in 0..p {
            for i in 0..=j {
                assert!((out[i + j * p] - expected[i + j * p]).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn column_major_copy_centers_columns() {
        let values = vec![1.0, 2.0, 3.0, 10.0, 20.0, 30.0];
        let centered = column_major_copy(&values, 3, 2, true);
        assert_eq!(centered, vec![-1.0, 0.0, 1.0, -10.0, 0.0, 10.0]);
        assert_eq!(column_major_copy(&values, 3, 2, false), values);
    }

    #[test]
    fn standardize_column_matches_two_pass_reference() {
        for &nrows in &[2usize, 5, 17, 2001] {
            let col = patterned(nrows, nrows as u64 + 7);
            let mut got = vec![f64::NAN; nrows];
            standardize_column(&col, &mut got);

            let mean = col.iter().sum::<f64>() / nrows as f64;
            let sdev = (col.iter().map(|&v| (v - mean).powi(2)).sum::<f64>()
                / (nrows as f64 - 1.0))
                .sqrt();
            let mut max_abs = 0.0f64;
            let mut max_rel = 0.0f64;
            for (&g, &v) in got.iter().zip(&col) {
                let want = (v - mean) / sdev;
                let abs_err = (g - want).abs();
                let rel_err = abs_err / want.abs().max(1e-8);
                max_abs = max_abs.max(abs_err);
                max_rel = max_rel.max(rel_err);
            }
            assert!(
                max_abs <= 1e-12,
                "nrows={nrows}: max_abs={max_abs:.3e} exceeded 1e-12"
            );
            assert!(
                max_rel <= 1e-10,
                "nrows={nrows}: max_rel={max_rel:.3e} exceeded 1e-10"
            );
        }
    }
}
