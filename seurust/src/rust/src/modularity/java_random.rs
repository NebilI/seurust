/// Java-compatible linear congruential generator (java.util.Random semantics).
#[derive(Clone)]
pub struct JavaRandom {
    seed: u64,
}

impl JavaRandom {
    pub fn new(seed: u64) -> Self {
        let mut rng = Self { seed: 0 };
        rng.set_seed(seed);
        rng
    }

    pub fn set_seed(&mut self, seed: u64) {
        self.seed = (seed ^ 0x5DEECE66D) & ((1u64 << 48) - 1);
    }

    fn next(&mut self, bits: i32) -> i32 {
        self.seed = (self.seed.wrapping_mul(0x5DEECE66D).wrapping_add(0xB)) & ((1u64 << 48) - 1);
        (self.seed >> (48 - bits)) as i32
    }

    pub fn next_int(&mut self, n: i32) -> i32 {
        if n <= 0 {
            panic!("n must be positive");
        }
        if (n & -n) == n {
            return ((n as u64 * self.next(31) as u64) >> 31) as i32;
        }
        loop {
            let bits = self.next(31);
            let val = bits % n;
            if bits - val + (n - 1) >= 0 {
                return val;
            }
        }
    }
}

pub fn fill_random_permutation(n_elements: i32, random: &mut JavaRandom, out: &mut [i32]) {
    let n = n_elements as usize;
    debug_assert_eq!(out.len(), n);
    for i in 0..n {
        unsafe { *out.get_unchecked_mut(i) = i as i32 };
    }
    if n <= 1 {
        return;
    }
    // Fast-path Barrett/exact modulo for non-power-of-two n: bit-identical to JavaRandom::next_int.
    if (n_elements & -n_elements) == n_elements {
        let n_u64 = n_elements as u64;
        for i in 0..n {
            let j = ((n_u64 * random.next(31) as u64) >> 31) as usize;
            unsafe {
                let a = *out.get_unchecked(i);
                let b = *out.get_unchecked(j);
                *out.get_unchecked_mut(i) = b;
                *out.get_unchecked_mut(j) = a;
            }
        }
    } else {
        let n_u64 = n_elements as u64;
        let recip = ((1u64 << 63) / n_u64) + 1;
        for i in 0..n {
            let j = loop {
                let bits = random.next(31);
                let q = (((bits as u64 as u128) * (recip as u128)) >> 63) as u64;
                let mut val = (bits as u64) - q * n_u64;
                if val >= n_u64 {
                    val -= n_u64;
                }
                let val_i32 = val as i32;
                if bits - val_i32 + (n_elements - 1) >= 0 {
                    break val_i32 as usize;
                }
            };
            unsafe {
                let a = *out.get_unchecked(i);
                let b = *out.get_unchecked(j);
                *out.get_unchecked_mut(i) = b;
                *out.get_unchecked_mut(j) = a;
            }
        }
    }
}

pub fn generate_random_permutation(n_elements: i32, random: &mut JavaRandom) -> Vec<i32> {
    let mut permutation = vec![0i32; n_elements as usize];
    fill_random_permutation(n_elements, random, &mut permutation);
    permutation
}
