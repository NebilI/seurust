//! FindAllMarkers sparse fold-change stats (Seurat 5.6).

use crate::sparse::{integers_uninit, rmatrix_with_data, CscView};
use crate::utils::par_col_chunk_map;
use extendr_api::prelude::*;
use rayon::prelude::*;

pub fn find_all_markers_sparse_fold_change_stats_impl(
    view: CscView<'_>,
    groups: &[i32],
    n_groups: i32,
    log_normalize: bool,
) -> extendr_api::Result<Robj> {
    let rows = view.nrows as usize;
    let cols = view.ncols as usize;
    if groups.len() != cols {
        return Err(extendr_api::Error::Other(
            "Length of groups must match the number of matrix columns.".into(),
        ));
    }
    let n_groups = n_groups.max(0) as usize;
    let matrix_size = rows * n_groups;

    let accs = par_col_chunk_map(view.p, cols, |c0, c1| {
        let mut acc = vec![(0.0f64, 0i32); matrix_size];
        for col in c0..c1 {
            let group = groups[col] - 1;
            if group < 0 || group as usize >= n_groups {
                continue;
            }
            let group_offset = group as usize * rows;
            let p0 = view.p[col] as usize;
            let p1 = view.p[col + 1] as usize;
            if log_normalize {
                for ptr in p0..p1 {
                    let row = unsafe { *view.i.get_unchecked(ptr) as usize };
                    let value = unsafe { *view.x.get_unchecked(ptr) };
                    let slot = unsafe { acc.get_unchecked_mut(group_offset + row) };
                    slot.0 += value.exp_m1();
                    slot.1 += (value > 0.0) as i32;
                }
            } else {
                for ptr in p0..p1 {
                    let row = unsafe { *view.i.get_unchecked(ptr) as usize };
                    let value = unsafe { *view.x.get_unchecked(ptr) };
                    let slot = unsafe { acc.get_unchecked_mut(group_offset + row) };
                    slot.0 += value;
                    slot.1 += (value > 0.0) as i32;
                }
            }
        }
        acc
    });

    let mut detected_r = integers_uninit(matrix_size);
    let mut total_detected_r = integers_uninit(rows);

    let group_sum_mat = rmatrix_with_data(rows, n_groups, |gs_out| {
        let det_out = if matrix_size > 0 {
            detected_r
                .as_robj_mut()
                .as_integer_slice_mut()
                .expect("integer detected")
        } else {
            &mut []
        };
        if accs.is_empty() {
            gs_out.fill(0.0);
            det_out.fill(0);
            return;
        }
        let chunk = matrix_size.div_ceil(accs.len().max(1)).max(256);
        gs_out
            .par_chunks_mut(chunk)
            .zip(det_out.par_chunks_mut(chunk))
            .enumerate()
            .for_each(|(b, (gs_c, det_c))| {
                let base = b * chunk;
                for j in 0..gs_c.len() {
                    let idx = base + j;
                    let mut s = 0.0;
                    let mut d = 0i32;
                    for acc in &accs {
                        let pair = unsafe { *acc.get_unchecked(idx) };
                        s += pair.0;
                        d += pair.1;
                    }
                    gs_c[j] = s;
                    det_c[j] = d;
                }
            });
    });

    let gs_slice = group_sum_mat.data();
    let det_slice = if matrix_size > 0 {
        detected_r
            .as_robj()
            .as_integer_slice()
            .expect("integer detected")
    } else {
        &[]
    };

    if rows > 0 {
        let tot_out = total_detected_r
            .as_robj_mut()
            .as_integer_slice_mut()
            .expect("integer total_detected");
        let row_chunk = rows.div_ceil(rayon::current_num_threads().max(1)).max(64);
        tot_out
            .par_chunks_mut(row_chunk)
            .enumerate()
            .for_each(|(b, tot_c)| {
                let r0 = b * row_chunk;
                for (j, slot) in tot_c.iter_mut().enumerate() {
                    let row = r0 + j;
                    let mut detected_sum = 0i32;
                    for group in 0..n_groups {
                        detected_sum += unsafe { *det_slice.get_unchecked(row + group * rows) };
                    }
                    *slot = detected_sum;
                }
            });
    }

    let rest_sum_mat = rmatrix_with_data(rows, n_groups, |rs_out| {
        if rows == 0 || n_groups == 0 {
            return;
        }
        rs_out
            .par_chunks_mut(rows)
            .enumerate()
            .for_each(|(group, rest_col)| {
                for row in 0..rows {
                    // Kahan sum of the other groups, matching the C++ rest_sum path.
                    let mut rest = 0.0;
                    let mut correction = 0.0;
                    for other in 0..n_groups {
                        if other == group {
                            continue;
                        }
                        let y = unsafe { *gs_slice.get_unchecked(row + other * rows) } - correction;
                        let t = rest + y;
                        correction = (t - rest) - y;
                        rest = t;
                    }
                    rest_col[row] = rest;
                }
            });
    });

    let mut detected_obj = Robj::from(detected_r);
    let _ = detected_obj.set_attrib("dim", Integers::from_values(vec![rows as i32, n_groups as i32]));

    Ok(Robj::from(list!(
        group_sum = group_sum_mat,
        rest_sum = rest_sum_mat,
        detected = detected_obj,
        total_detected = total_detected_r
    )))
}
