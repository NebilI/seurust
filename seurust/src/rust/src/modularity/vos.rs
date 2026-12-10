use super::clustering::Clustering;
use super::java_random::{fill_random_permutation, JavaRandom};
use super::network::Network;
use std::sync::Arc;

struct SlmLevelScratch {
    offsets: Vec<usize>,
    nodes: Vec<i32>,
    subnetwork_node: Vec<i32>,
    sub_net: Network,
    sub_clustering: Clustering,
    new_cluster_ids: Vec<i32>,
    n_nodes_per_cluster_reduced: Vec<i32>,
    reduced_net: Network,
    reduced_clustering: Clustering,
}

impl SlmLevelScratch {
    fn new() -> Self {
        Self {
            offsets: Vec::new(),
            nodes: Vec::new(),
            subnetwork_node: Vec::new(),
            sub_net: Network::new(),
            sub_clustering: Clustering::new(0),
            new_cluster_ids: Vec::new(),
            n_nodes_per_cluster_reduced: Vec::new(),
            reduced_net: Network::new(),
            reduced_clustering: Clustering::new(0),
        }
    }
}

pub struct LocalMovingScratch {
    cluster_weight: Vec<f64>,
    n_nodes_per_cluster: Vec<i32>,
    unused_cluster: Vec<i32>,
    edge_weight_per_cluster: Vec<f64>,
    neighboring_cluster: Vec<i32>,
    new_cluster: Vec<i32>,
    node_permutation: Vec<i32>,
    levels: Vec<SlmLevelScratch>,
}

impl LocalMovingScratch {
    pub fn new(n_nodes: usize) -> Self {
        Self {
            cluster_weight: vec![0.0; n_nodes],
            n_nodes_per_cluster: vec![0; n_nodes],
            unused_cluster: vec![0; n_nodes],
            edge_weight_per_cluster: vec![0.0; n_nodes],
            neighboring_cluster: vec![0; n_nodes + 1],
            new_cluster: vec![0; n_nodes],
            node_permutation: vec![0; n_nodes],
            levels: Vec::new(),
        }
    }

    fn take_level(&mut self) -> SlmLevelScratch {
        self.levels.pop().unwrap_or_else(SlmLevelScratch::new)
    }

    fn put_level(&mut self, level: SlmLevelScratch) {
        self.levels.push(level);
    }

    fn ensure_len(&mut self, n: usize) {
        if self.cluster_weight.len() < n {
            self.cluster_weight.resize(n, 0.0);
            self.n_nodes_per_cluster.resize(n, 0);
            self.unused_cluster.resize(n, 0);
            self.edge_weight_per_cluster.resize(n, 0.0);
            self.neighboring_cluster.resize(n + 1, 0);
            self.new_cluster.resize(n, 0);
            self.node_permutation.resize(n, 0);
        }
    }
}

fn run_local_moving_core(
    network: &Network,
    clustering: &mut Clustering,
    resolution: f64,
    random: &mut JavaRandom,
    scratch: &mut LocalMovingScratch,
) -> bool {
    let mut update = false;
    let n_nodes = network.n_nodes;
    if n_nodes == 1 {
        return false;
    }
    let n = n_nodes as usize;
    scratch.ensure_len(n);

    let cluster_weight = &mut scratch.cluster_weight[..n];
    let n_nodes_per_cluster = &mut scratch.n_nodes_per_cluster[..n];
    let unused_cluster = &mut scratch.unused_cluster[..n];
    let edge_weight_per_cluster = &mut scratch.edge_weight_per_cluster[..n];
    let neighboring_cluster = &mut scratch.neighboring_cluster[..n + 1];
    let new_cluster = &mut scratch.new_cluster[..n];
    let node_permutation = &mut scratch.node_permutation[..n];

    cluster_weight.fill(0.0);
    n_nodes_per_cluster.fill(0);

    let cluster = &mut clustering.cluster;
    let node_weight = &network.node_weight;
    let first_neighbor_index = &network.first_neighbor_index;
    let neighbor = &network.neighbor;
    let edge_weight = &network.edge_weight;

    for i in 0..n {
        let c = unsafe { *cluster.get_unchecked(i) } as usize;
        unsafe {
            *cluster_weight.get_unchecked_mut(c) += *node_weight.get_unchecked(i);
            *n_nodes_per_cluster.get_unchecked_mut(c) += 1;
        }
    }

    let mut n_unused_clusters = 0usize;
    for i in 0..n {
        if unsafe { *n_nodes_per_cluster.get_unchecked(i) } == 0 {
            unsafe { *unused_cluster.get_unchecked_mut(n_unused_clusters) = i as i32 };
            n_unused_clusters += 1;
        }
    }

    fill_random_permutation(n_nodes, random, node_permutation);
    let mut n_stable_nodes = 0i32;
    let mut i = 0usize;
    let res = resolution;

    loop {
        let j = unsafe { *node_permutation.get_unchecked(i) };
        let ju = j as usize;
        let old_cluster_i32 = unsafe { *cluster.get_unchecked(ju) };
        let old_cluster = old_cluster_i32 as usize;
        let node_w = unsafe { *node_weight.get_unchecked(ju) };

        let start = unsafe { *first_neighbor_index.get_unchecked(ju) } as usize;
        let end = unsafe { *first_neighbor_index.get_unchecked(ju + 1) } as usize;

        let mut ew_old = 0.0;
        let mut k = start;
        // Fast path for interior nodes whose neighbors are all in `old_cluster`.
        if unsafe { *n_nodes_per_cluster.get_unchecked(old_cluster) } > 1 {
            while k < end {
                let nbr = unsafe { *neighbor.get_unchecked(k) } as usize;
                let l = unsafe { *cluster.get_unchecked(nbr) };
                if l != old_cluster_i32 {
                    break;
                }
                ew_old += unsafe { *edge_weight.get_unchecked(k) };
                k += 1;
            }

            if k == end && ew_old > 0.0 {
                let cw_after = unsafe { *cluster_weight.get_unchecked(old_cluster) } - node_w;
                if ew_old > node_w * cw_after * res {
                    n_stable_nodes += 1;
                    i += 1;
                    if i == n {
                        i = 0;
                    }
                    if n_stable_nodes >= n_nodes {
                        break;
                    }
                    continue;
                }
            }
        }

        let mut n_neighboring_clusters = 0usize;
        if ew_old > 0.0 {
            unsafe {
                *neighboring_cluster.get_unchecked_mut(0) = old_cluster_i32;
                *edge_weight_per_cluster.get_unchecked_mut(old_cluster) = ew_old;
            }
            n_neighboring_clusters = 1;
        }
        while k < end {
            let nbr = unsafe { *neighbor.get_unchecked(k) } as usize;
            let w = unsafe { *edge_weight.get_unchecked(k) };
            let l = unsafe { *cluster.get_unchecked(nbr) };
            let l_idx = l as usize;
            let ew = unsafe { edge_weight_per_cluster.get_unchecked_mut(l_idx) };
            let is_new = (*ew == 0.0) as usize;
            unsafe { *neighboring_cluster.get_unchecked_mut(n_neighboring_clusters) = l };
            n_neighboring_clusters += is_new;
            *ew += w;
            k += 1;
        }

        unsafe {
            *cluster_weight.get_unchecked_mut(old_cluster) -= node_w;
            let cnt = n_nodes_per_cluster.get_unchecked_mut(old_cluster);
            *cnt -= 1;
            if *cnt == 0 {
                *unused_cluster.get_unchecked_mut(n_unused_clusters) = old_cluster_i32;
                n_unused_clusters += 1;
            }
        }

        let node_w_res = node_w * res;
        let mut best_cluster = -1i32;
        let mut max_quality_function = 0.0;
        for k_idx in 0..n_neighboring_clusters {
            let l = unsafe { *neighboring_cluster.get_unchecked(k_idx) };
            let l_idx = l as usize;
            let ew = unsafe { edge_weight_per_cluster.get_unchecked_mut(l_idx) };
            let cw = unsafe { *cluster_weight.get_unchecked(l_idx) };
            let quality_function = *ew - node_w_res * cw;
            if (quality_function > max_quality_function)
                || ((quality_function == max_quality_function) && (l < best_cluster))
            {
                best_cluster = l;
                max_quality_function = quality_function;
            }
            *ew = 0.0;
        }

        if max_quality_function == 0.0 {
            n_unused_clusters -= 1;
            best_cluster = unsafe { *unused_cluster.get_unchecked(n_unused_clusters) };
        }

        let best = best_cluster as usize;
        unsafe {
            *cluster_weight.get_unchecked_mut(best) += node_w;
            *n_nodes_per_cluster.get_unchecked_mut(best) += 1;
        }
        if best_cluster == old_cluster_i32 {
            n_stable_nodes += 1;
        } else {
            unsafe { *cluster.get_unchecked_mut(ju) = best_cluster };
            n_stable_nodes = 1;
            update = true;
        }

        i += 1;
        if i == n {
            i = 0;
        }

        if n_stable_nodes >= n_nodes {
            break;
        }
    }

    clustering.n_clusters = 0;
    for i in 0..n {
        if unsafe { *n_nodes_per_cluster.get_unchecked(i) } > 0 {
            unsafe { *new_cluster.get_unchecked_mut(i) = clustering.n_clusters };
            clustering.n_clusters += 1;
        }
    }
    for i in 0..n {
        unsafe {
            let c = *cluster.get_unchecked(i) as usize;
            *cluster.get_unchecked_mut(i) = *new_cluster.get_unchecked(c);
        }
    }

    update
}

fn run_louvain_core(
    network: &Network,
    clustering: &mut Clustering,
    resolution: f64,
    random: &mut JavaRandom,
    scratch: &mut LocalMovingScratch,
) -> bool {
    if network.n_nodes == 1 {
        return false;
    }
    let mut update = run_local_moving_core(network, clustering, resolution, random, scratch);
    if clustering.n_clusters < network.n_nodes {
        let mut lvl = scratch.take_level();
        network.fill_reduced_network_in_place(
            clustering,
            &mut lvl.offsets,
            &mut lvl.nodes,
            &mut lvl.reduced_net,
        );
        lvl.reduced_clustering
            .reset_singletons(lvl.reduced_net.n_nodes as usize);
        let update2 = run_louvain_core(
            &lvl.reduced_net,
            &mut lvl.reduced_clustering,
            resolution,
            random,
            scratch,
        );
        if update2 {
            update = true;
            clustering.merge_clusters(&lvl.reduced_clustering);
        }
        scratch.put_level(lvl);
    }
    update
}

fn run_smart_local_moving_core(
    network: &Network,
    clustering: &mut Clustering,
    resolution: f64,
    random: &mut JavaRandom,
    scratch: &mut LocalMovingScratch,
) -> bool {
    if network.n_nodes == 1 {
        return false;
    }

    let mut update = run_local_moving_core(network, clustering, resolution, random, scratch);
    if clustering.n_clusters < network.n_nodes {
        let nc = clustering.n_clusters as usize;
        let nn = network.n_nodes as usize;
        let mut lvl = scratch.take_level();
        clustering.fill_nodes_per_cluster_flat(&mut lvl.offsets, &mut lvl.nodes);
        if lvl.subnetwork_node.len() < nn {
            lvl.subnetwork_node.resize(nn, 0);
        }
        lvl.new_cluster_ids.resize(nn, 0);
        lvl.n_nodes_per_cluster_reduced.resize(nc, 0);

        let mut next_cluster = 0i32;

        for idx in 0..nc {
            let cluster_nodes = &lvl.nodes[lvl.offsets[idx]..lvl.offsets[idx + 1]];
            if cluster_nodes.len() == 1 {
                lvl.new_cluster_ids[cluster_nodes[0] as usize] = next_cluster;
                next_cluster += 1;
                lvl.n_nodes_per_cluster_reduced[idx] = 1;
            } else {
                network.fill_subnetwork_in_place(
                    clustering,
                    idx as i32,
                    cluster_nodes,
                    &mut lvl.subnetwork_node,
                    &mut lvl.sub_net,
                );
                lvl.sub_clustering.reset_singletons(cluster_nodes.len());

                run_local_moving_core(
                    &lvl.sub_net,
                    &mut lvl.sub_clustering,
                    resolution,
                    random,
                    scratch,
                );
                let base = next_cluster;
                for (j, &orig_node) in cluster_nodes.iter().enumerate() {
                    unsafe {
                        *lvl.new_cluster_ids.get_unchecked_mut(orig_node as usize) =
                            base + *lvl.sub_clustering.cluster.get_unchecked(j);
                    }
                }
                next_cluster += lvl.sub_clustering.n_clusters;
                lvl.n_nodes_per_cluster_reduced[idx] = lvl.sub_clustering.n_clusters;
            }
        }
        std::mem::swap(&mut clustering.cluster, &mut lvl.new_cluster_ids);
        clustering.n_clusters = next_cluster;

        network.fill_reduced_network_in_place(
            clustering,
            &mut lvl.offsets,
            &mut lvl.nodes,
            &mut lvl.reduced_net,
        );
        lvl.reduced_clustering
            .reset_singletons(lvl.reduced_net.n_nodes as usize);

        let mut idx = 0usize;
        for (j, &n) in lvl.n_nodes_per_cluster_reduced.iter().enumerate() {
            let j_i32 = j as i32;
            for _ in 0..n {
                lvl.reduced_clustering.cluster[idx] = j_i32;
                idx += 1;
            }
        }
        lvl.reduced_clustering.n_clusters = nc as i32;

        update |= run_smart_local_moving_core(
            &lvl.reduced_net,
            &mut lvl.reduced_clustering,
            resolution,
            random,
            scratch,
        );
        clustering.merge_clusters(&lvl.reduced_clustering);
        scratch.put_level(lvl);
    }
    update
}

pub struct VOSClusteringTechnique {
    pub network: Arc<Network>,
    pub clustering: Clustering,
    pub resolution: f64,
}

impl VOSClusteringTechnique {
    pub fn new(network: Arc<Network>, resolution: f64) -> Self {
        let n_nodes = network.n_nodes();
        let mut clustering = Clustering::new(n_nodes);
        clustering.init_singleton_clusters();
        Self {
            network,
            clustering,
            resolution,
        }
    }

    pub fn with_clustering(network: Arc<Network>, clustering: Clustering, resolution: f64) -> Self {
        Self {
            network,
            clustering,
            resolution,
        }
    }

    pub fn calc_quality_function(&self) -> f64 {
        let mut quality_function = 0.0;
        for i in 0..self.network.n_nodes as usize {
            let j = self.clustering.cluster[i];
            let start = self.network.first_neighbor_index[i] as usize;
            let end = self.network.first_neighbor_index[i + 1] as usize;
            let neighbors = &self.network.neighbor[start..end];
            let weights = &self.network.edge_weight[start..end];
            for (&nbr, &w) in neighbors.iter().zip(weights.iter()) {
                if self.clustering.cluster[nbr as usize] == j {
                    quality_function += w;
                }
            }
        }
        quality_function += self.network.total_edge_weight_self_links;

        let mut cluster_weight = vec![0.0; self.clustering.n_clusters as usize];
        for i in 0..self.network.n_nodes as usize {
            cluster_weight[self.clustering.cluster[i] as usize] += self.network.node_weight[i];
        }
        for i in 0..self.clustering.n_clusters as usize {
            quality_function -= cluster_weight[i] * cluster_weight[i] * self.resolution;
        }

        quality_function
            / (2.0 * self.network.get_total_edge_weight()
                + self.network.total_edge_weight_self_links)
    }

    pub fn run_local_moving_algorithm(&mut self, random: &mut JavaRandom) -> bool {
        let mut scratch = LocalMovingScratch::new(self.network.n_nodes as usize);
        self.run_local_moving_algorithm_with_scratch(random, &mut scratch)
    }

    pub fn run_local_moving_algorithm_with_scratch(
        &mut self,
        random: &mut JavaRandom,
        scratch: &mut LocalMovingScratch,
    ) -> bool {
        run_local_moving_core(
            &self.network,
            &mut self.clustering,
            self.resolution,
            random,
            scratch,
        )
    }

    pub fn run_louvain_algorithm(&mut self, random: &mut JavaRandom) -> bool {
        let mut scratch = LocalMovingScratch::new(self.network.n_nodes as usize);
        self.run_louvain_with_scratch(random, &mut scratch)
    }

    pub fn run_louvain_with_scratch(
        &mut self,
        random: &mut JavaRandom,
        scratch: &mut LocalMovingScratch,
    ) -> bool {
        run_louvain_core(
            &self.network,
            &mut self.clustering,
            self.resolution,
            random,
            scratch,
        )
    }

    pub fn run_iterated_louvain_algorithm(
        &mut self,
        max_n_iterations: i32,
        random: &mut JavaRandom,
    ) -> bool {
        let mut update;
        let mut i = 0;
        loop {
            update = self.run_louvain_algorithm(random);
            i += 1;
            if i >= max_n_iterations || !update {
                break;
            }
        }
        (i > 1) || update
    }

    pub fn run_louvain_algorithm_with_multilevel_refinement(
        &mut self,
        random: &mut JavaRandom,
    ) -> bool {
        if self.network.n_nodes == 1 {
            return false;
        }

        let mut update = self.run_local_moving_algorithm(random);
        if self.clustering.n_clusters < self.network.n_nodes {
            let reduced = self.network.create_reduced_network(&self.clustering);
            let mut vos = VOSClusteringTechnique::new(Arc::new(reduced), self.resolution);
            let update2 = vos.run_louvain_algorithm_with_multilevel_refinement(random);
            if update2 {
                update = true;
                self.clustering.merge_clusters(&vos.clustering);
                self.run_local_moving_algorithm(random);
            }
        }
        update
    }

    pub fn run_iterated_louvain_algorithm_with_multilevel_refinement(
        &mut self,
        max_n_iterations: i32,
        random: &mut JavaRandom,
    ) -> bool {
        let mut update;
        let mut i = 0;
        loop {
            update = self.run_louvain_algorithm_with_multilevel_refinement(random);
            i += 1;
            if i >= max_n_iterations || !update {
                break;
            }
        }
        (i > 1) || update
    }

    pub fn run_smart_local_moving_algorithm(&mut self, random: &mut JavaRandom) -> bool {
        let mut scratch = LocalMovingScratch::new(self.network.n_nodes as usize);
        self.run_smart_local_moving_with_scratch(random, &mut scratch)
    }

    pub fn run_smart_local_moving_with_scratch(
        &mut self,
        random: &mut JavaRandom,
        scratch: &mut LocalMovingScratch,
    ) -> bool {
        run_smart_local_moving_core(
            &self.network,
            &mut self.clustering,
            self.resolution,
            random,
            scratch,
        )
    }

    pub fn run_iterated_smart_local_moving_algorithm(
        &mut self,
        n_iterations: i32,
        random: &mut JavaRandom,
    ) -> bool {
        let mut update = false;
        for _ in 0..n_iterations {
            update |= self.run_smart_local_moving_algorithm(random);
        }
        update
    }

    pub fn remove_cluster(&mut self, cluster: i32) -> i32 {
        let mut cluster_weight = vec![0.0; self.clustering.n_clusters as usize];
        let mut total_edge_weight_per_cluster = vec![0.0; self.clustering.n_clusters as usize];

        for i in 0..self.network.n_nodes {
            let iu = i as usize;
            cluster_weight[self.clustering.cluster[iu] as usize] += self.network.node_weight[iu];
            if self.clustering.cluster[iu] == cluster {
                let start = self.network.first_neighbor_index[i as usize] as usize;
                let end = self.network.first_neighbor_index[(i + 1) as usize] as usize;
                for j in start..end {
                    total_edge_weight_per_cluster
                        [self.clustering.cluster[self.network.neighbor[j] as usize] as usize] +=
                        self.network.edge_weight[j];
                }
            }
        }

        let mut best = -1i32;
        let mut max_quality_function = 0.0;
        for j in 0..self.clustering.n_clusters {
            if (j != cluster) && (cluster_weight[j as usize] > 0.0) {
                let quality_function =
                    total_edge_weight_per_cluster[j as usize] / cluster_weight[j as usize];
                if quality_function > max_quality_function {
                    best = j;
                    max_quality_function = quality_function;
                }
            }
        }

        if best >= 0 {
            for j in 0..self.network.n_nodes {
                let ju = j as usize;
                if self.clustering.cluster[ju] == cluster {
                    self.clustering.cluster[ju] = best;
                }
            }
            if cluster == self.clustering.n_clusters - 1 {
                self.clustering.n_clusters =
                    *self.clustering.cluster.iter().max().unwrap_or(&0) + 1;
            }
        }
        best
    }

    pub fn remove_small_clusters(&mut self, min_n_nodes_per_cluster: i32) {
        let reduced = self.network.create_reduced_network(&self.clustering);
        let mut vos = VOSClusteringTechnique::new(Arc::new(reduced), self.resolution);
        let mut n_nodes_per_cluster = self.clustering.get_n_nodes_per_cluster();

        loop {
            let mut best = -1i32;
            let mut min_count = min_n_nodes_per_cluster;
            for k in 0..vos.clustering.n_clusters {
                if (n_nodes_per_cluster[k as usize] > 0)
                    && (n_nodes_per_cluster[k as usize] < min_count)
                {
                    best = k;
                    min_count = n_nodes_per_cluster[k as usize];
                }
            }

            if best < 0 {
                break;
            }

            let merged = vos.remove_cluster(best);
            if merged >= 0 {
                n_nodes_per_cluster[merged as usize] += n_nodes_per_cluster[best as usize];
            }
            n_nodes_per_cluster[best as usize] = 0;
        }

        self.clustering.merge_clusters(&vos.clustering);
    }
}
