use crate::row_sum_kernels::row_sums_into;
use crate::sparse::doubles_uninit;
use extendr_api::prelude::*;

pub fn row_sum_slices(x: &[f64], i: &[i32], rows: i32) -> Vec<f64> {
    let n_rows = rows as usize;
    let mut rowsum = vec![0.0; n_rows];
    for (&row, &val) in i.iter().zip(x.iter()) {
        rowsum[row as usize] += val;
    }
    rowsum
}

/// Row sums (or means when `divisor` is set) written straight into a fresh R
/// vector: no intermediate `Vec`, no copy, no separate divide pass. Large
/// inputs are split across rayon threads (see `row_sum_kernels`).
fn row_sums_to_r(x: &Doubles, i: &Integers, rows: i32, divisor: Option<f64>) -> Doubles {
    let n_rows = usize::try_from(rows).expect("non-negative rows");
    let x_data = x.as_robj().as_real_slice().expect("numeric x");
    let i_data = i.as_robj().as_integer_slice().expect("integer i");
    let mut out = doubles_uninit(n_rows);
    if n_rows > 0 {
        let buf = out
            .as_robj_mut()
            .as_real_slice_mut()
            .expect("numeric output");
        row_sums_into(x_data, i_data, buf, divisor);
    }
    out
}

pub fn row_sum_dgcmatrix_impl(x: &Doubles, i: &Integers, rows: i32) -> Doubles {
    row_sums_to_r(x, i, rows, None)
}

pub fn row_mean_dgcmatrix_impl(x: &Doubles, i: &Integers, rows: i32, cols: i32) -> Doubles {
    row_sums_to_r(x, i, rows, Some(cols as f64))
}

pub fn row_var_dgcmatrix_impl(x: &Doubles, i: &Integers, rows: i32, cols: i32) -> Doubles {
    use rayon::prelude::*;

    let n_rows = rows as usize;
    let ncol_f = cols as f64;
    let denom = (cols - 1) as f64;

    let x_data = x.as_robj().as_real_slice().expect("numeric x");
    let i_data = i.as_robj().as_integer_slice().expect("integer i");

    let mut out = doubles_uninit(n_rows);
    if n_rows == 0 {
        return out;
    }
    let dst = out
        .as_robj_mut()
        .as_real_slice_mut()
        .expect("numeric output");

    let nnz = x_data.len();
    let n_threads = rayon::current_num_threads().max(1);
    if nnz < 32_768 || n_threads <= 1 {
        let mut acc = vec![[0.0f64; 2]; n_rows];
        for (&row, &val) in i_data.iter().zip(x_data.iter()) {
            let slot = unsafe { acc.get_unchecked_mut(row as usize) };
            slot[0] += val;
            slot[1] += val * val;
        }
        for k in 0..n_rows {
            let sum = acc[k][0];
            let sumsq = acc[k][1];
            dst[k] = ((sumsq - sum * sum / ncol_f) / denom).max(0.0);
        }
        return out;
    }

    let chunk_size = nnz.div_ceil(n_threads);
    let accs: Vec<Vec<[f64; 2]>> = (0..n_threads)
        .into_par_iter()
        .filter_map(|t| {
            let lo = t * chunk_size;
            let hi = (lo + chunk_size).min(nnz);
            if lo >= hi {
                return None;
            }
            let mut acc = vec![[0.0f64; 2]; n_rows];
            for idx in lo..hi {
                let row = unsafe { *i_data.get_unchecked(idx) as usize };
                let val = unsafe { *x_data.get_unchecked(idx) };
                let slot = unsafe { acc.get_unchecked_mut(row) };
                slot[0] += val;
                slot[1] += val * val;
            }
            Some(acc)
        })
        .collect();

    let row_chunk = n_rows.div_ceil(accs.len().max(1)).max(64);
    dst.par_chunks_mut(row_chunk)
        .enumerate()
        .for_each(|(b, out_chunk)| {
            let r0 = b * row_chunk;
            for (j, slot) in out_chunk.iter_mut().enumerate() {
                let r = r0 + j;
                let mut sum = 0.0;
                let mut sumsq = 0.0;
                for acc in &accs {
                    sum += acc[r][0];
                    sumsq += acc[r][1];
                }
                *slot = ((sumsq - sum * sum / ncol_f) / denom).max(0.0);
            }
        });

    out
}

#[cfg(test)]
mod tests {
    use super::row_sum_slices;

    #[test]
    fn row_sum_slices_adds_by_row_index() {
        let x = [1.0, 2.0, 3.0, 4.0];
        let i = [0, 0, 1, 2];
        let sums = row_sum_slices(&x, &i, 3);
        assert_eq!(sums, vec![3.0, 3.0, 4.0]);
    }

    #[test]
    fn row_sum_slices_handles_empty_input() {
        let sums = row_sum_slices(&[], &[], 2);
        assert_eq!(sums, vec![0.0, 0.0]);
    }

    #[test]
    fn row_sum_matches_manual() {
        let result = row_sum_slices(&[1.0, 2.0, 3.0, 4.0], &[0, 1, 0, 2], 3);
        assert_eq!(result, vec![4.0, 2.0, 4.0]);
    }

    #[test]
    fn row_mean_divides_by_cols() {
        let mut rowsum = row_sum_slices(&[2.0, 4.0], &[0, 1], 2);
        for v in rowsum.iter_mut() {
            *v /= 4.0;
        }
        assert_eq!(rowsum, vec![0.5, 1.0]);
    }
}
