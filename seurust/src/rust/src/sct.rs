//! SCTransform Pearson residuals and corrected counts (Seurat 5.6).

use crate::sparse::{build_dgcmatrix, doubles_uninit, rmatrix_with_data, CscView};
use crate::utils::par_col_chunk_map;
use extendr_api::prelude::*;
use rayon::prelude::*;

#[cfg(test)]
fn sct_model_var(mu: f64, theta: f64) -> f64 {
    sct_model_var_inv(mu, if theta.is_finite() { 1.0 / theta } else { 0.0 })
}

#[inline(always)]
fn sct_model_var_inv(mu: f64, inv_theta: f64) -> f64 {
    mu + mu * mu * inv_theta
}

#[inline(always)]
fn sct_clip(value: f64, lower: f64, upper: f64) -> f64 {
    value.max(lower).min(upper)
}

struct ChunkSctOut {
    res_sum: Vec<f64>,
    res_sq_sum: Vec<f64>,
    corr_i: Vec<i32>,
    corr_x: Vec<f64>,
    col_lens: Vec<i32>,
}

pub fn sct_residual_stats_and_corrected_impl(
    view: CscView<'_>,
    theta: &[f64],
    intercept: &[f64],
    slope: &[f64],
    log_umi: &[f64],
    target_log_umi: f64,
    min_var: f64,
    residual_clip_min: f64,
    residual_clip_max: f64,
    compute_corrected: bool,
) -> extendr_api::Result<Robj> {
    let rows = view.nrows as usize;
    let cols = view.ncols as usize;
    let exp_intercept: Vec<f64> = intercept.iter().map(|v| v.exp()).collect();
    let inv_theta: Vec<f64> = theta
        .iter()
        .map(|&t| if t.is_finite() { 1.0 / t } else { 0.0 })
        .collect();
    let first_slope = if rows == 0 { 0.0 } else { slope[0] };
    let common_slope = slope.iter().all(|s| (s - first_slope).abs() <= 1e-12);

    let (target_mu, target_sqrt_var) = if compute_corrected {
        let mut tmu = vec![0.0; rows];
        let mut tsv = vec![0.0; rows];
        if common_slope {
            let target_factor = (first_slope * target_log_umi).exp();
            for row in 0..rows {
                tmu[row] = exp_intercept[row] * target_factor;
                tsv[row] = sct_model_var_inv(tmu[row], inv_theta[row]).sqrt();
            }
        } else {
            for row in 0..rows {
                tmu[row] = exp_intercept[row] * (slope[row] * target_log_umi).exp();
                tsv[row] = sct_model_var_inv(tmu[row], inv_theta[row]).sqrt();
            }
        }
        (tmu, tsv)
    } else {
        (Vec::new(), Vec::new())
    };

    let target_can_emit_zero =
        compute_corrected && target_mu.iter().any(|&m| m > 0.5);

    let chunks: Vec<ChunkSctOut> = par_col_chunk_map(view.p, cols, |c0, c1| {
        let mut res_sum = vec![0.0; rows];
        let mut res_sq_sum = vec![0.0; rows];
        let n_cols_chunk = c1 - c0;
        let nnz_hint = if !compute_corrected || c1 <= c0 {
            0
        } else if target_can_emit_zero {
            n_cols_chunk * rows
        } else {
            (view.p[c1] - view.p[c0]).max(0) as usize
        };
        let mut corr_i: Vec<i32> = Vec::with_capacity(nnz_hint);
        let mut corr_x: Vec<f64> = Vec::with_capacity(nnz_hint);
        let mut col_lens = if compute_corrected {
            Vec::with_capacity(n_cols_chunk)
        } else {
            Vec::new()
        };

        for col in c0..c1 {
            let log_umi_col = log_umi[col];
            let start = view.p[col] as usize;
            let end = view.p[col + 1] as usize;
            let col_start_len = corr_i.len();

            if common_slope {
                let common_factor = (first_slope * log_umi_col).exp();
                if compute_corrected {
                    corr_i.reserve(rows);
                    corr_x.reserve(rows);
                    let mut out_len = corr_i.len();
                    let ci_ptr = corr_i.as_mut_ptr();
                    let cx_ptr = corr_x.as_mut_ptr();
                    let mut row_pos = 0usize;
                    for ptr in start..end {
                        let nz_row = unsafe { *view.i.get_unchecked(ptr) as usize };
                        for row in row_pos..nz_row {
                            let mu = unsafe { *exp_intercept.get_unchecked(row) } * common_factor;
                            let var = sct_model_var_inv(mu, unsafe { *inv_theta.get_unchecked(row) })
                                .max(min_var);
                            let residual = -mu / var.sqrt();
                            let clipped = sct_clip(residual, residual_clip_min, residual_clip_max);
                            unsafe {
                                *res_sum.get_unchecked_mut(row) += clipped;
                                *res_sq_sum.get_unchecked_mut(row) += clipped * clipped;
                                let raw = *target_mu.get_unchecked(row)
                                    + residual * *target_sqrt_var.get_unchecked(row);
                                if raw > 0.5 {
                                    *ci_ptr.add(out_len) = row as i32;
                                    *cx_ptr.add(out_len) = raw.round_ties_even();
                                    out_len += 1;
                                }
                            }
                        }
                        let y_value = unsafe { *view.x.get_unchecked(ptr) };
                        let mu = unsafe { *exp_intercept.get_unchecked(nz_row) } * common_factor;
                        let var =
                            sct_model_var_inv(mu, unsafe { *inv_theta.get_unchecked(nz_row) })
                                .max(min_var);
                        let residual = (y_value - mu) / var.sqrt();
                        let clipped = sct_clip(residual, residual_clip_min, residual_clip_max);
                        unsafe {
                            *res_sum.get_unchecked_mut(nz_row) += clipped;
                            *res_sq_sum.get_unchecked_mut(nz_row) += clipped * clipped;
                            let raw = *target_mu.get_unchecked(nz_row)
                                + residual * *target_sqrt_var.get_unchecked(nz_row);
                            if raw > 0.5 {
                                *ci_ptr.add(out_len) = nz_row as i32;
                                *cx_ptr.add(out_len) = raw.round_ties_even();
                                out_len += 1;
                            }
                        }
                        row_pos = nz_row + 1;
                    }
                    for row in row_pos..rows {
                        let mu = unsafe { *exp_intercept.get_unchecked(row) } * common_factor;
                        let var = sct_model_var_inv(mu, unsafe { *inv_theta.get_unchecked(row) })
                            .max(min_var);
                        let residual = -mu / var.sqrt();
                        let clipped = sct_clip(residual, residual_clip_min, residual_clip_max);
                        unsafe {
                            *res_sum.get_unchecked_mut(row) += clipped;
                            *res_sq_sum.get_unchecked_mut(row) += clipped * clipped;
                            let raw = *target_mu.get_unchecked(row)
                                + residual * *target_sqrt_var.get_unchecked(row);
                            if raw > 0.5 {
                                *ci_ptr.add(out_len) = row as i32;
                                *cx_ptr.add(out_len) = raw.round_ties_even();
                                out_len += 1;
                            }
                        }
                    }
                    unsafe {
                        corr_i.set_len(out_len);
                        corr_x.set_len(out_len);
                    }
                } else {
                    let mut row_pos = 0usize;
                    for ptr in start..end {
                        let nz_row = unsafe { *view.i.get_unchecked(ptr) as usize };
                        for row in row_pos..nz_row {
                            let mu = unsafe { *exp_intercept.get_unchecked(row) } * common_factor;
                            let var = sct_model_var_inv(mu, unsafe { *inv_theta.get_unchecked(row) })
                                .max(min_var);
                            let residual = -mu / var.sqrt();
                            let clipped = sct_clip(residual, residual_clip_min, residual_clip_max);
                            unsafe {
                                *res_sum.get_unchecked_mut(row) += clipped;
                                *res_sq_sum.get_unchecked_mut(row) += clipped * clipped;
                            }
                        }
                        let y_value = unsafe { *view.x.get_unchecked(ptr) };
                        let mu = unsafe { *exp_intercept.get_unchecked(nz_row) } * common_factor;
                        let var =
                            sct_model_var_inv(mu, unsafe { *inv_theta.get_unchecked(nz_row) })
                                .max(min_var);
                        let residual = (y_value - mu) / var.sqrt();
                        let clipped = sct_clip(residual, residual_clip_min, residual_clip_max);
                        unsafe {
                            *res_sum.get_unchecked_mut(nz_row) += clipped;
                            *res_sq_sum.get_unchecked_mut(nz_row) += clipped * clipped;
                        }
                        row_pos = nz_row + 1;
                    }
                    for row in row_pos..rows {
                        let mu = unsafe { *exp_intercept.get_unchecked(row) } * common_factor;
                        let var = sct_model_var_inv(mu, unsafe { *inv_theta.get_unchecked(row) })
                            .max(min_var);
                        let residual = -mu / var.sqrt();
                        let clipped = sct_clip(residual, residual_clip_min, residual_clip_max);
                        unsafe {
                            *res_sum.get_unchecked_mut(row) += clipped;
                            *res_sq_sum.get_unchecked_mut(row) += clipped * clipped;
                        }
                    }
                }
            } else {
                let mut ptr = start;
                for row in 0..rows {
                    let mut y_value = 0.0;
                    if ptr < end && unsafe { *view.i.get_unchecked(ptr) as usize } == row {
                        y_value = unsafe { *view.x.get_unchecked(ptr) };
                        ptr += 1;
                    }
                    let mu = unsafe { *exp_intercept.get_unchecked(row) }
                        * (unsafe { *slope.get_unchecked(row) } * log_umi_col).exp();
                    let var = sct_model_var_inv(mu, unsafe { *inv_theta.get_unchecked(row) })
                        .max(min_var);
                    let residual = (y_value - mu) / var.sqrt();
                    let clipped = sct_clip(residual, residual_clip_min, residual_clip_max);
                    unsafe {
                        *res_sum.get_unchecked_mut(row) += clipped;
                        *res_sq_sum.get_unchecked_mut(row) += clipped * clipped;
                    }
                    if compute_corrected {
                        let corrected = (unsafe { *target_mu.get_unchecked(row) }
                            + residual * unsafe { *target_sqrt_var.get_unchecked(row) })
                            .round_ties_even();
                        if corrected > 0.0 {
                            corr_i.push(row as i32);
                            corr_x.push(corrected);
                        }
                    }
                }
            }
            if compute_corrected {
                col_lens.push((corr_i.len() - col_start_len) as i32);
            }
        }

        ChunkSctOut {
            res_sum,
            res_sq_sum,
            corr_i,
            corr_x,
            col_lens,
        }
    });

    let cols_d = cols as f64;
    let denom = (cols.max(2) - 1) as f64;
    let mut residual_mean = doubles_uninit(rows);
    let mut residual_variance = doubles_uninit(rows);
    if rows > 0 {
        let mean_s = residual_mean
            .as_robj_mut()
            .as_real_slice_mut()
            .expect("numeric residual_mean");
        let var_s = residual_variance
            .as_robj_mut()
            .as_real_slice_mut()
            .expect("numeric residual_variance");
        if chunks.is_empty() {
            mean_s.fill(0.0);
            var_s.fill(0.0);
        } else {
            for row in 0..rows {
                let mut sum = 0.0;
                let mut sq_sum = 0.0;
                for ch in &chunks {
                    sum += ch.res_sum[row];
                    sq_sum += ch.res_sq_sum[row];
                }
                mean_s[row] = sum / cols_d;
                var_s[row] = (sq_sum - sum * sum / cols_d) / denom;
            }
        }
    }

    if compute_corrected {
        let mut chunk_offsets = Vec::with_capacity(chunks.len() + 1);
        let mut total_nnz = 0usize;
        chunk_offsets.push(0usize);
        for ch in &chunks {
            total_nnz += ch.corr_i.len();
            chunk_offsets.push(total_nnz);
        }
        let corrected = build_dgcmatrix(view.nrows, view.ncols, total_nnz, |x_out, i_out, p_out| {
            let mut col_idx = 0usize;
            for (ci, ch) in chunks.iter().enumerate() {
                let mut cur = chunk_offsets[ci] as i32;
                for &clen in &ch.col_lens {
                    p_out[col_idx] = cur;
                    cur += clen;
                    col_idx += 1;
                }
            }
            p_out[cols] = total_nnz as i32;

            let i_addr = i_out.as_mut_ptr() as usize;
            let x_addr = x_out.as_mut_ptr() as usize;
            chunks.par_iter().enumerate().for_each(|(ci, ch)| {
                let len = ch.corr_i.len();
                if len > 0 {
                    let off = chunk_offsets[ci];
                    unsafe {
                        std::ptr::copy_nonoverlapping(
                            ch.corr_i.as_ptr(),
                            (i_addr as *mut i32).add(off),
                            len,
                        );
                        std::ptr::copy_nonoverlapping(
                            ch.corr_x.as_ptr(),
                            (x_addr as *mut f64).add(off),
                            len,
                        );
                    }
                }
            });
        })?;
        Ok(Robj::from(list!(
            residual_mean = residual_mean,
            residual_variance = residual_variance,
            corrected = corrected
        )))
    } else {
        Ok(Robj::from(list!(
            residual_mean = residual_mean,
            residual_variance = residual_variance
        )))
    }
}

pub fn sct_pearson_residual_matrix_impl(
    view: CscView<'_>,
    theta: &[f64],
    intercept: &[f64],
    slope: &[f64],
    log_umi: &[f64],
    feature_index: &[i32],
    min_var: &[f64],
    clip_min: f64,
    clip_max: f64,
    do_center: bool,
) -> extendr_api::Result<RMatrix<f64>> {
    let rows = view.nrows as usize;
    let cols = view.ncols as usize;
    let selected = feature_index.len();
    if min_var.len() != 1 && min_var.len() != selected {
        return Err(extendr_api::Error::Other(
            "min_var must have length 1 or match feature_index".into(),
        ));
    }
    let mut row_to_selected = vec![-1i32; rows];
    let mut selected_inv_theta = vec![0.0; selected];
    let mut selected_exp_intercept = vec![0.0; selected];
    let mut selected_slope = vec![0.0; selected];
    let mut selected_min_var = vec![0.0; selected];
    let first_slope = if selected > 0 {
        slope[feature_index[0] as usize]
    } else {
        0.0
    };
    let mut common_slope = true;
    for (idx, &feat) in feature_index.iter().enumerate() {
        let row = feat as usize;
        row_to_selected[row] = idx as i32;
        let t = theta[row];
        selected_inv_theta[idx] = if t.is_finite() { 1.0 / t } else { 0.0 };
        selected_exp_intercept[idx] = intercept[row].exp();
        selected_slope[idx] = slope[row];
        selected_min_var[idx] = if min_var.len() == 1 {
            min_var[0]
        } else {
            min_var[idx]
        };
        if (selected_slope[idx] - first_slope).abs() > 1e-12 {
            common_slope = false;
        }
    }

    let mut row_sum = vec![0.0; selected];
    let mut out = rmatrix_with_data(selected, cols, |out| {
        if selected == 0 || cols == 0 {
            return;
        }
        let cols_per_chunk = (cols / (rayon::current_num_threads() * 2).max(1)).max(16);
        let sums: Vec<Vec<f64>> = out
            .par_chunks_mut(selected * cols_per_chunk)
            .enumerate()
            .map(|(chunk_idx, chunk)| {
                let c0 = chunk_idx * cols_per_chunk;
                let chunk_cols = chunk.len() / selected;
                let mut local_y = vec![0.0; selected];
                let mut local_sum = vec![0.0; selected];
                for offset in 0..chunk_cols {
                    let col = c0 + offset;
                    local_y.fill(0.0);
                    for ptr in view.p[col] as usize..view.p[col + 1] as usize {
                        let selected_row = unsafe { *row_to_selected.get_unchecked(*view.i.get_unchecked(ptr) as usize) };
                        if selected_row >= 0 {
                            unsafe { *local_y.get_unchecked_mut(selected_row as usize) = *view.x.get_unchecked(ptr) };
                        }
                    }
                    let log_umi_col = log_umi[col];
                    let out_col = &mut chunk[offset * selected..(offset + 1) * selected];
                    if common_slope {
                        let common_factor = (first_slope * log_umi_col).exp();
                        for idx in 0..selected {
                            let mu = unsafe { *selected_exp_intercept.get_unchecked(idx) } * common_factor;
                            let variance = sct_model_var_inv(mu, unsafe { *selected_inv_theta.get_unchecked(idx) })
                                .max(unsafe { *selected_min_var.get_unchecked(idx) });
                            let residual = (unsafe { *local_y.get_unchecked(idx) } - mu) / variance.sqrt();
                            let clipped = sct_clip(residual, clip_min, clip_max);
                            unsafe {
                                *out_col.get_unchecked_mut(idx) = clipped;
                                *local_sum.get_unchecked_mut(idx) += clipped;
                            }
                        }
                    } else {
                        for idx in 0..selected {
                            let mu = unsafe { *selected_exp_intercept.get_unchecked(idx) }
                                * (unsafe { *selected_slope.get_unchecked(idx) } * log_umi_col).exp();
                            let variance = sct_model_var_inv(mu, unsafe { *selected_inv_theta.get_unchecked(idx) })
                                .max(unsafe { *selected_min_var.get_unchecked(idx) });
                            let residual = (unsafe { *local_y.get_unchecked(idx) } - mu) / variance.sqrt();
                            let clipped = sct_clip(residual, clip_min, clip_max);
                            unsafe {
                                *out_col.get_unchecked_mut(idx) = clipped;
                                *local_sum.get_unchecked_mut(idx) += clipped;
                            }
                        }
                    }
                }
                local_sum
            })
            .collect();
        for local in sums {
            for idx in 0..selected {
                row_sum[idx] += local[idx];
            }
        }
    });

    if do_center && cols > 0 && selected > 0 {
        let inv_cols = 1.0 / cols as f64;
        let means: Vec<f64> = row_sum.iter().map(|&s| s * inv_cols).collect();
        out.data_mut()
            .par_chunks_mut(selected)
            .for_each(|col| {
                for idx in 0..selected {
                    col[idx] -= means[idx];
                }
            });
    }

    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn model_var_poisson_when_theta_is_inf() {
        assert_eq!(sct_model_var(4.0, f64::INFINITY), 4.0);
        assert!((sct_model_var(4.0, 2.0) - (4.0 + 8.0)).abs() < 1e-12);
    }
}
