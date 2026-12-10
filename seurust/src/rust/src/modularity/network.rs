use super::clustering::Clustering;

pub struct Network {
    pub n_nodes: i32,
    pub n_edges: i32,
    pub node_weight: Vec<f64>,
    pub first_neighbor_index: Vec<i32>,
    pub neighbor: Vec<i32>,
    pub edge_weight: Vec<f64>,
    pub total_edge_weight_self_links: f64,
    /// `sum(edge_weight) / 2`, cached so quality evaluations skip a scan.
    pub total_edge_weight: f64,
}

impl Network {
    pub fn new() -> Self {
        Self {
            n_nodes: 0,
            n_edges: 0,
            node_weight: Vec::new(),
            first_neighbor_index: Vec::new(),
            neighbor: Vec::new(),
            edge_weight: Vec::new(),
            total_edge_weight_self_links: 0.0,
            total_edge_weight: 0.0,
        }
    }

    fn node_weights_from_edges(
        n_nodes: i32,
        first_neighbor_index: &[i32],
        edge_weight: &[f64],
    ) -> Vec<f64> {
        (0..n_nodes as usize)
            .map(|i| {
                let start = first_neighbor_index[i] as usize;
                let end = first_neighbor_index[i + 1] as usize;
                edge_weight[start..end].iter().sum()
            })
            .collect()
    }

    fn cached_total_edge_weight(edge_weight: &[f64]) -> f64 {
        edge_weight.iter().sum::<f64>() / 2.0
    }

    pub fn from_adjacency_owned(
        n_nodes: i32,
        node_weight: Option<Vec<f64>>,
        first_neighbor_index: Vec<i32>,
        neighbor: Vec<i32>,
        edge_weight_vec: Vec<f64>,
    ) -> Self {
        let n_edges = neighbor.len() as i32;
        let node_weight_vec = match node_weight {
            Some(nw) => nw,
            None => Self::node_weights_from_edges(n_nodes, &first_neighbor_index, &edge_weight_vec),
        };
        let total_edge_weight = Self::cached_total_edge_weight(&edge_weight_vec);

        Self {
            n_nodes,
            n_edges,
            node_weight: node_weight_vec,
            first_neighbor_index,
            neighbor,
            edge_weight: edge_weight_vec,
            total_edge_weight_self_links: 0.0,
            total_edge_weight,
        }
    }

    pub fn from_adjacency(
        n_nodes: i32,
        node_weight: Option<&[f64]>,
        first_neighbor_index: Vec<i32>,
        neighbor: Vec<i32>,
        edge_weight: Option<&[f64]>,
    ) -> Self {
        let n_edges = neighbor.len() as i32;
        let edge_weight_vec = match edge_weight {
            Some(ew) => ew.to_vec(),
            None => vec![1.0; n_edges as usize],
        };
        Self::from_adjacency_owned(
            n_nodes,
            node_weight.map(|nw| nw.to_vec()),
            first_neighbor_index,
            neighbor,
            edge_weight_vec,
        )
    }

    pub fn from_edge_list(
        n_nodes: i32,
        node_weight: Option<&[f64]>,
        edge: &[Vec<i32>],
        edge_weight: Option<&[f64]>,
    ) -> Self {
        if edge.len() != 2 || edge[0].len() != edge[1].len() {
            panic!("Edge was supposed to be an array with 2 columns of equal size.");
        }

        let mut neighbor = vec![0; edge[0].len()];
        let mut edge_weight2 = vec![0.0; edge[0].len()];
        let mut first_neighbor_index = vec![0; (n_nodes + 1) as usize];
        let mut n_edges = 0i32;
        let mut total_edge_weight_self_links = 0.0;
        let mut i = 1i32;

        for j in 0..edge[0].len() {
            if edge[0][j] != edge[1][j] {
                if edge[0][j] >= i {
                    while i <= edge[0][j] {
                        first_neighbor_index[i as usize] = n_edges;
                        i += 1;
                    }
                }
                neighbor[n_edges as usize] = edge[1][j];
                edge_weight2[n_edges as usize] = edge_weight.map(|ew| ew[j]).unwrap_or(1.0);
                n_edges += 1;
            } else {
                total_edge_weight_self_links += edge_weight.map(|ew| ew[j]).unwrap_or(1.0);
            }
        }
        for idx in i..=n_nodes {
            first_neighbor_index[idx as usize] = n_edges;
        }

        neighbor.truncate(n_edges as usize);
        edge_weight2.truncate(n_edges as usize);

        let node_weight_vec = if let Some(nw) = node_weight {
            nw.to_vec()
        } else {
            Self::node_weights_from_edges(n_nodes, &first_neighbor_index, &edge_weight2)
        };
        let total_edge_weight = Self::cached_total_edge_weight(&edge_weight2);

        Self {
            n_nodes,
            n_edges,
            node_weight: node_weight_vec,
            first_neighbor_index,
            neighbor,
            edge_weight: edge_weight2,
            total_edge_weight_self_links,
            total_edge_weight,
        }
    }

    pub fn n_nodes(&self) -> i32 {
        self.n_nodes
    }

    pub fn n_edges(&self) -> i32 {
        self.n_edges / 2
    }

    pub fn get_total_node_weight(&self) -> f64 {
        self.node_weight.iter().sum()
    }

    pub fn get_total_edge_weight(&self) -> f64 {
        self.total_edge_weight
    }

    pub fn get_total_edge_weight_node(&self, node: i32) -> f64 {
        let start = self.first_neighbor_index[node as usize] as usize;
        let end = self.first_neighbor_index[(node + 1) as usize] as usize;
        self.edge_weight[start..end].iter().sum()
    }

    pub fn get_total_edge_weight_per_node(&self) -> Vec<f64> {
        (0..self.n_nodes)
            .map(|i| self.get_total_edge_weight_node(i))
            .collect()
    }

    pub fn create_subnetworks(&self, clustering: &Clustering) -> Vec<Network> {
        let (offsets, nodes) = clustering.get_nodes_per_cluster_flat();
        self.create_subnetworks_from_flat(clustering, &offsets, &nodes)
    }

    pub fn create_subnetworks_from_flat(
        &self,
        clustering: &Clustering,
        offsets: &[usize],
        nodes: &[i32],
    ) -> Vec<Network> {
        let nc = clustering.n_clusters as usize;
        let mut subnetwork_node = vec![0; self.n_nodes as usize];
        let mut subnetwork_neighbor = Vec::new();
        let mut subnetwork_edge_weight = Vec::new();

        (0..nc)
            .map(|i| {
                let cluster_nodes = &nodes[offsets[i]..offsets[i + 1]];
                self.create_subnetwork_fast(
                    clustering,
                    i as i32,
                    cluster_nodes,
                    &mut subnetwork_node,
                    &mut subnetwork_neighbor,
                    &mut subnetwork_edge_weight,
                )
            })
            .collect()
    }

    pub fn fill_reduced_network_in_place(
        &self,
        clustering: &Clustering,
        offsets: &mut Vec<usize>,
        nodes: &mut Vec<i32>,
        reduced: &mut Network,
    ) {
        let nc = clustering.n_clusters as usize;
        reduced.n_nodes = clustering.n_clusters;
        reduced.n_edges = 0;
        reduced.node_weight.clear();
        reduced.node_weight.resize(nc, 0.0);
        reduced.first_neighbor_index.clear();
        reduced.first_neighbor_index.resize(nc + 1, 0);
        reduced.total_edge_weight_self_links = self.total_edge_weight_self_links;
        reduced.neighbor.clear();
        reduced.edge_weight.clear();

        let cap = nc.saturating_mul(nc).min(self.n_edges as usize);
        if reduced.neighbor.capacity() < cap {
            reduced.neighbor.reserve(cap - reduced.neighbor.len());
            reduced.edge_weight.reserve(cap - reduced.edge_weight.len());
        }

        let mut reduced_network_neighbor2 = vec![0i32; nc + 1];
        let mut reduced_network_edge_weight2 = vec![0.0f64; nc];

        clustering.fill_nodes_per_cluster_flat(offsets, nodes);
        let cluster_slice = &clustering.cluster;

        for i in 0..nc {
            let i_i32 = i as i32;
            let mut j = 0usize;
            let mut nw = 0.0;
            for &l in &nodes[offsets[i]..offsets[i + 1]] {
                let lu = l as usize;
                nw += unsafe { *self.node_weight.get_unchecked(lu) };

                let start = unsafe { *self.first_neighbor_index.get_unchecked(lu) } as usize;
                let end = unsafe { *self.first_neighbor_index.get_unchecked(lu + 1) } as usize;
                for k in start..end {
                    let nbr = unsafe { *self.neighbor.get_unchecked(k) } as usize;
                    let w = unsafe { *self.edge_weight.get_unchecked(k) };
                    let n = unsafe { *cluster_slice.get_unchecked(nbr) };
                    if n != i_i32 {
                        let nu = n as usize;
                        let slot = unsafe { reduced_network_edge_weight2.get_unchecked_mut(nu) };
                        let is_new = (*slot == 0.0) as usize;
                        unsafe { *reduced_network_neighbor2.get_unchecked_mut(j) = n };
                        j += is_new;
                        *slot += w;
                    } else {
                        reduced.total_edge_weight_self_links += w;
                    }
                }
            }
            reduced.node_weight[i] = nw;

            for k in 0..j {
                let n = unsafe { *reduced_network_neighbor2.get_unchecked(k) };
                let nu = n as usize;
                reduced.neighbor.push(n);
                let slot = unsafe { reduced_network_edge_weight2.get_unchecked_mut(nu) };
                reduced.edge_weight.push(*slot);
                *slot = 0.0;
            }
            reduced.n_edges += j as i32;
            reduced.first_neighbor_index[i + 1] = reduced.n_edges;
        }
        reduced.total_edge_weight = 0.0;
    }

    pub fn create_reduced_network(&self, clustering: &Clustering) -> Network {
        let mut offsets = Vec::new();
        let mut nodes = Vec::new();
        let mut reduced = Network::new();
        self.fill_reduced_network_in_place(clustering, &mut offsets, &mut nodes, &mut reduced);
        reduced.total_edge_weight = Self::cached_total_edge_weight(&reduced.edge_weight);
        reduced
    }

    /// Clone network state for a fresh VOS random start (same topology/weights).
    pub fn clone_for_run(&self) -> Network {
        Network {
            n_nodes: self.n_nodes,
            n_edges: self.n_edges,
            node_weight: self.node_weight.clone(),
            first_neighbor_index: self.first_neighbor_index.clone(),
            neighbor: self.neighbor.clone(),
            edge_weight: self.edge_weight.clone(),
            total_edge_weight_self_links: self.total_edge_weight_self_links,
            total_edge_weight: self.total_edge_weight,
        }
    }

    /// Populate `sub` in-place with the induced subnetwork of `cluster`,
    /// reusing `sub`'s internal buffers to avoid per-cluster allocations.
    pub fn fill_subnetwork_in_place(
        &self,
        clustering: &Clustering,
        cluster: i32,
        node: &[i32],
        subnetwork_node: &mut [i32],
        sub: &mut Network,
    ) {
        sub.n_nodes = node.len() as i32;
        sub.node_weight.clear();
        sub.first_neighbor_index.clear();
        sub.neighbor.clear();
        sub.edge_weight.clear();

        for (i, &n) in node.iter().enumerate() {
            unsafe { *subnetwork_node.get_unchecked_mut(n as usize) = i as i32 };
        }

        sub.node_weight.reserve(node.len());
        sub.first_neighbor_index.reserve(node.len() + 1);
        sub.first_neighbor_index.push(0);

        let cluster_slice = &clustering.cluster;
        for &j in node {
            let ju = j as usize;
            sub.node_weight
                .push(unsafe { *self.node_weight.get_unchecked(ju) });
            let start = unsafe { *self.first_neighbor_index.get_unchecked(ju) } as usize;
            let end = unsafe { *self.first_neighbor_index.get_unchecked(ju + 1) } as usize;
            let deg = end - start;
            sub.neighbor.reserve(deg);
            sub.edge_weight.reserve(deg);
            let mut e_len = sub.neighbor.len();
            let nbr_out = sub.neighbor.as_mut_ptr();
            let wt_out = sub.edge_weight.as_mut_ptr();
            for k in start..end {
                let nu = unsafe { *self.neighbor.get_unchecked(k) } as usize;
                if unsafe { *cluster_slice.get_unchecked(nu) } == cluster {
                    unsafe {
                        *nbr_out.add(e_len) = *subnetwork_node.get_unchecked(nu);
                        *wt_out.add(e_len) = *self.edge_weight.get_unchecked(k);
                    }
                    e_len += 1;
                }
            }
            unsafe {
                sub.neighbor.set_len(e_len);
                sub.edge_weight.set_len(e_len);
            }
            sub.first_neighbor_index.push(e_len as i32);
        }

        sub.n_edges = sub.neighbor.len() as i32;
        sub.total_edge_weight_self_links = 0.0;
        sub.total_edge_weight = 0.0;
    }

    fn create_subnetwork_fast(
        &self,
        clustering: &Clustering,
        cluster: i32,
        node: &[i32],
        subnetwork_node: &mut [i32],
        subnetwork_neighbor: &mut Vec<i32>,
        subnetwork_edge_weight: &mut Vec<f64>,
    ) -> Network {
        let mut subnetwork = Network::new();
        subnetwork.n_nodes = node.len() as i32;

        if subnetwork.n_nodes == 1 {
            subnetwork.n_edges = 0;
            subnetwork.node_weight = vec![self.node_weight[node[0] as usize]];
            subnetwork.first_neighbor_index = vec![0, 0];
            subnetwork.neighbor = Vec::new();
            subnetwork.edge_weight = Vec::new();
        } else {
            for (i, &n) in node.iter().enumerate() {
                subnetwork_node[n as usize] = i as i32;
            }

            subnetwork_neighbor.clear();
            subnetwork_edge_weight.clear();
            let mut node_weight = Vec::with_capacity(node.len());
            let mut first_neighbor_index = Vec::with_capacity(node.len() + 1);
            first_neighbor_index.push(0);

            let cluster_slice = &clustering.cluster;
            for &j in node {
                let ju = j as usize;
                node_weight.push(self.node_weight[ju]);
                let start = self.first_neighbor_index[ju] as usize;
                let end = self.first_neighbor_index[ju + 1] as usize;
                let nbrs = &self.neighbor[start..end];
                let wts = &self.edge_weight[start..end];
                for (&nbr, &w) in nbrs.iter().zip(wts.iter()) {
                    let nu = nbr as usize;
                    if unsafe { *cluster_slice.get_unchecked(nu) } == cluster {
                        subnetwork_neighbor.push(unsafe { *subnetwork_node.get_unchecked(nu) });
                        subnetwork_edge_weight.push(w);
                    }
                }
                first_neighbor_index.push(subnetwork_neighbor.len() as i32);
            }

            subnetwork.n_edges = subnetwork_neighbor.len() as i32;
            subnetwork.node_weight = node_weight;
            subnetwork.first_neighbor_index = first_neighbor_index;
            subnetwork.neighbor = subnetwork_neighbor.clone();
            subnetwork.edge_weight = subnetwork_edge_weight.clone();
        }

        subnetwork.total_edge_weight_self_links = 0.0;
        subnetwork.total_edge_weight = Self::cached_total_edge_weight(&subnetwork.edge_weight);
        subnetwork
    }
}

/// Build a modularity network directly from a symmetric SNN dgCMatrix (lower triangle).
pub fn network_from_snn_csc(
    x: &[f64],
    i: &[i32],
    p: &[i32],
    nrows: i32,
    ncols: i32,
    modularity_function: i32,
) -> Result<Network, String> {
    let n_nodes = nrows.max(ncols);
    let nc = ncols as usize;
    let mut n_neighbors = vec![0i32; n_nodes as usize];
    let mut lower_starts = vec![0usize; nc];
    let mut edge_count = 0usize;

    for col in 0..nc {
        let start = p[col] as usize;
        let end = p[col + 1] as usize;
        let col_i32 = col as i32;
        let first = start + i[start..end].partition_point(|&r| r <= col_i32);
        lower_starts[col] = first;
        let count = end - first;
        if count > 0 {
            n_neighbors[col] += count as i32;
            for idx in first..end {
                let row = unsafe { *i.get_unchecked(idx) } as usize;
                unsafe { *n_neighbors.get_unchecked_mut(row) += 1 };
            }
            edge_count += count;
        }
    }

    if edge_count == 0 {
        return Err("Matrix contained no network data.  Check format.".to_string());
    }

    let mut first_neighbor_index = vec![0i32; (n_nodes + 1) as usize];
    let mut n_edges = 0i32;
    for node in 0..n_nodes as usize {
        first_neighbor_index[node] = n_edges;
        n_edges += n_neighbors[node];
    }
    first_neighbor_index[n_nodes as usize] = n_edges;

    let mut neighbor = vec![0i32; n_edges as usize];
    let mut edge_weight2 = vec![0.0f64; n_edges as usize];
    let mut cursor = first_neighbor_index[..n_nodes as usize].to_vec();

    for col in 0..nc {
        let first = lower_starts[col];
        let end = p[col + 1] as usize;
        let col_i32 = col as i32;
        let mut col_pos = cursor[col] as usize;
        for idx in first..end {
            let row = unsafe { *i.get_unchecked(idx) };
            let row_u = row as usize;
            let weight = unsafe { *x.get_unchecked(idx) };

            unsafe {
                *neighbor.get_unchecked_mut(col_pos) = row;
                *edge_weight2.get_unchecked_mut(col_pos) = weight;
            }
            col_pos += 1;

            let row_pos = unsafe {
                let cp = cursor.get_unchecked_mut(row_u);
                let cur = *cp as usize;
                *cp = (cur + 1) as i32;
                cur
            };
            unsafe {
                *neighbor.get_unchecked_mut(row_pos) = col_i32;
                *edge_weight2.get_unchecked_mut(row_pos) = weight;
            }
        }
        cursor[col] = col_pos as i32;
    }

    Ok(if modularity_function == 1 {
        Network::from_adjacency_owned(
            n_nodes,
            None,
            first_neighbor_index,
            neighbor,
            edge_weight2,
        )
    } else {
        let node_weight = vec![1.0; n_nodes as usize];
        Network::from_adjacency_owned(
            n_nodes,
            Some(node_weight),
            first_neighbor_index,
            neighbor,
            edge_weight2,
        )
    })
}

pub fn matrix_to_network(
    node1: &[i32],
    node2: &[i32],
    edge_weight1: &[f64],
    modularity_function: i32,
    n_nodes: i32,
) -> Network {
    let mut n_neighbors = vec![0; n_nodes as usize];
    for i in 0..node1.len() {
        if node1[i] < node2[i] {
            n_neighbors[node1[i] as usize] += 1;
            n_neighbors[node2[i] as usize] += 1;
        }
    }

    let mut first_neighbor_index = vec![0; (n_nodes + 1) as usize];
    let mut n_edges = 0i32;
    for i in 0..n_nodes {
        first_neighbor_index[i as usize] = n_edges;
        n_edges += n_neighbors[i as usize];
    }
    first_neighbor_index[n_nodes as usize] = n_edges;

    let mut neighbor = vec![0; n_edges as usize];
    let mut edge_weight2 = vec![0.0; n_edges as usize];
    n_neighbors.fill(0);

    for i in 0..node1.len() {
        if node1[i] < node2[i] {
            let mut j = first_neighbor_index[node1[i] as usize] + n_neighbors[node1[i] as usize];
            neighbor[j as usize] = node2[i];
            edge_weight2[j as usize] = edge_weight1[i];
            n_neighbors[node1[i] as usize] += 1;

            j = first_neighbor_index[node2[i] as usize] + n_neighbors[node2[i] as usize];
            neighbor[j as usize] = node1[i];
            edge_weight2[j as usize] = edge_weight1[i];
            n_neighbors[node2[i] as usize] += 1;
        }
    }

    if modularity_function == 1 {
        Network::from_adjacency(
            n_nodes,
            None,
            first_neighbor_index,
            neighbor,
            Some(&edge_weight2),
        )
    } else {
        let node_weight = vec![1.0; n_nodes as usize];
        Network::from_adjacency(
            n_nodes,
            Some(&node_weight),
            first_neighbor_index,
            neighbor,
            Some(&edge_weight2),
        )
    }
}

pub fn split(s: &str, delimiter: char) -> Vec<String> {
    s.split(delimiter).map(|t| t.to_string()).collect()
}

pub fn read_input_file(fname: &str, modularity_function: i32) -> Result<Network, String> {
    let content =
        std::fs::read_to_string(fname).map_err(|_| "File could not be opened.".to_string())?;

    let lines: Vec<&str> = content.lines().collect();
    let n_lines = lines.len();

    let mut node1 = vec![0; n_lines];
    let mut node2 = vec![0; n_lines];
    let mut edge_weight1 = vec![1.0; n_lines];

    for (j, line) in lines.iter().enumerate() {
        let splitted_line = split(line, '\t');
        node1[j] = splitted_line[0]
            .parse()
            .map_err(|e: std::num::ParseIntError| e.to_string())?;
        node2[j] = splitted_line[1]
            .parse()
            .map_err(|e: std::num::ParseIntError| e.to_string())?;
        if splitted_line.len() > 2 {
            edge_weight1[j] = splitted_line[2]
                .parse()
                .map_err(|e: std::num::ParseFloatError| e.to_string())?;
        }
    }

    let n_nodes = node1.iter().chain(node2.iter()).max().unwrap_or(&0) + 1;
    Ok(matrix_to_network(
        &node1,
        &node2,
        &edge_weight1,
        modularity_function,
        n_nodes,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn from_adjacency_derives_node_weights_and_caches_total() {
        let first = vec![0, 1, 2];
        let neighbor = vec![1, 0];
        let ew = vec![2.0, 2.0];
        let net = Network::from_adjacency(2, None, first, neighbor, Some(&ew));
        assert_eq!(net.node_weight, vec![2.0, 2.0]);
        assert!((net.get_total_edge_weight() - 2.0).abs() < 1e-12);
        assert_eq!(net.get_total_edge_weight_per_node(), vec![2.0, 2.0]);
    }

    #[test]
    fn from_adjacency_keeps_supplied_node_weights() {
        let first = vec![0, 1, 2];
        let neighbor = vec![1, 0];
        let ew = vec![2.0, 2.0];
        let nw = vec![1.0, 1.0];
        let net = Network::from_adjacency(2, Some(&nw), first, neighbor, Some(&ew));
        assert_eq!(net.node_weight, nw);
        assert!((net.get_total_edge_weight() - 2.0).abs() < 1e-12);
    }
}
