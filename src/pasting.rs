#![allow(non_snake_case, non_camel_case_types, non_upper_case_globals)]
use itertools::{iproduct};
use core::num;
use std::convert::Infallible;
use std::hash::{Hash};
use std::collections::{HashMap, HashSet};
use itertools::Itertools;
use std::io::Write;
use std::fs::File;
use std::io::BufWriter;
use rayon::prelude::*; // For parallel processing

type BitSet = u32; 
#[derive(Debug, Clone)]
struct Graph {
    adjacency_matrix: Vec<BitSet>,
}
impl Graph {
    fn new(adjacency_matrix: Vec<BitSet>) -> Self {
        Graph { adjacency_matrix }
    }
    fn num_vertices(&self) -> u8 {
        self.adjacency_matrix.len() as u8
    }
    fn get_bit(&self, i: u8) -> BitSet {
        if cfg!(debug_assertions) {
            assert!(i < self.num_vertices());
        }
        1 << (self.num_vertices() - i - 1)
    }
    fn neighbors(&self, i: u8) -> BitSet {
        self.adjacency_matrix[i as usize]
    }
    fn anti_neighbors(&self, i: u8) -> BitSet {
        !self.get_bit(i) & !self.neighbors(i) & ((1 << self.num_vertices()) - 1)
    }
    fn has_edge(&self, i: u8, j: u8) -> bool {
        let bit = self.get_bit(j);
        (self.neighbors(i) & bit) != 0
    }
    fn add_edge(&mut self, i: u8, j: u8) {
        self.adjacency_matrix[i as usize] |= self.get_bit(j);
        self.adjacency_matrix[j as usize] |= self.get_bit(i);
    }
    fn bitset_to_vec(&self, bitset: BitSet) -> Vec<u8> {
        (0..self.num_vertices()).filter(|&i| (bitset & self.get_bit(i)) != 0).collect()
    }
    fn bitset_to_set(&self, bitset: BitSet) -> HashSet<u8> {
        self.bitset_to_vec(bitset).into_iter().collect()
    }
    fn from_graph6_string(s: String) -> Self {
        let line_vec = s.as_bytes();
        let num_vertices = line_vec[0] - 63;
        let size = u16::from(num_vertices) * (u16::from(num_vertices) - 1) / 2;
        let mut bit_vect: Vec<u8> = vec![0; (size + 6).into()];
        
        let mut i = 0;
        let mut fixed_letter;
        for letter in line_vec[1..].iter() {
            fixed_letter = letter - 63;
            for bit_place in (0..6).rev() {
                bit_vect[i] = (fixed_letter & (1 << bit_place)) >> bit_place;
                i += 1;
            }
        }

        let mut adj_mat: Vec<u32> = vec![0; num_vertices.into()];
        i = 0;
        for column in 1..num_vertices {
            for row in 0..column {
                adj_mat[usize::from(row)] |= u32::from(bit_vect[i]) << (num_vertices - column - 1);
                adj_mat[usize::from(column)] |= u32::from(bit_vect[i]) << (num_vertices - row - 1);
                i += 1;
            }
        }
        Graph::new(adj_mat)
    }
    fn to_graph6_string(&self) -> String {
        let num_vertices = self.num_vertices();
        let size = u16::from(num_vertices) * (u16::from(num_vertices) - 1) / 2;
        let mut bit_vect: Vec<u8> = vec![0; size.into()];

        let mut i = 0;
        for column in 1..num_vertices {
            for row in 0..column {
                let bit = self.has_edge(row, column);
                bit_vect[i] = bit as u8;
                i += 1;
            }
        }

        let mut g6_str = String::new();
        g6_str.push((num_vertices + 63) as char);
        for chunk in bit_vect.chunks(6) {
            let mut fixed_letter = 0;
            for (j, &bit) in chunk.iter().enumerate() {
                fixed_letter |= bit << (5 - j);
            }
            g6_str.push((fixed_letter + 63) as char);
        }
        g6_str
    }
}

fn read_graphs_from_file(path: &str) -> Vec<Graph> {
    let content = std::fs::read_to_string(path).expect("Failed to read file");

    content.lines().map(|line| {
        Graph::from_graph6_string(line.to_string())
    }).collect::<Vec<_>>()
}
fn write_graphs_to_buffer(graphs: &[Graph], buffer: &mut BufWriter<File>) {
    for graph in graphs {
        let g6_str = graph.to_graph6_string();
        writeln!(buffer, "{}", g6_str).expect("Failed to write to buffer");
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct K_class {
    // since each K is in R(J3, K5), the isomorphism classes of K 
    // can be uniquely represented by the number of edges and isolated vertices
    num_edges: u8,
    num_isolated: u8,
}

impl K_class {
    fn from_graph(graph: &Graph, K: BitSet) -> Self {
        // Warning: This assumes the graph has a K in R(J3, K5)
        let K_vec = graph.bitset_to_vec(K);
        if cfg!(debug_assertions) {
            assert!(K_vec.iter().all(|&v| (K & graph.neighbors(v)).count_ones() <= 1));
        }
        let num_edges = K_vec.iter()
            .map(|&v| (K & graph.neighbors(v)).count_ones() as u8)
            .sum::<u8>() / 2; // each edge is counted twice

        let num_isolated = K_vec.len() as u8 - 2*num_edges; 
            // assuming each edge connects two vertices

        if cfg!(debug_assertions) {
            assert!(num_edges + num_isolated < 5);
        }

        K_class { num_edges, num_isolated }
    }
}

pub fn get_all_pastes(infile: &str, outdir: &str, min_degree: u8) -> Result<(), Infallible> {
    let graphs = read_graphs_from_file(infile);
    println!("Read {} graphs from {}", graphs.len(), infile);
    println!();
    let start = std::time::Instant::now();
    let mut K_class_to_graphs: HashMap<K_class, Vec<(u8, &Graph)>> = HashMap::new();
    for graph in &graphs {
        for v in 0..graph.num_vertices() {
            let K = graph.neighbors(v);
            if K.count_ones() < min_degree as u32 {
                continue; // skip vertices with degree less than min_degree
            }
            let K_class = K_class::from_graph(&graph, K);
            K_class_to_graphs.entry(K_class)
                .or_insert_with(Vec::new)
                .push((v, graph));
        }
    }
    let elapsed = start.elapsed();
    println!("Found {} K_classes in {} graphs in {:?}", K_class_to_graphs.len(), graphs.len(), elapsed);
    println!();

    let start2 = std::time::Instant::now();
    for (K_class, gs) in K_class_to_graphs {
        let mut num_pastes: u128 = 0;
        println!("Processing {} graphs in K_class {:?}", gs.len(), K_class);
        let num_in_edges = K_class.num_edges * 2;
        let num_isolated = K_class.num_isolated;
        let outfile = format!("{}/K_class_{}_{}.g6", outdir, num_in_edges, num_isolated);

        let file = File::create(&outfile).expect("Failed to create/truncate output file");
        let mut writer = BufWriter::new(file);

        gs.iter()
            .for_each(|(a, G)|{
                let pastes = gs.par_iter()
                    .flat_map(|(b, H)| {
                        try_paste_together(*a, G, *b, H)
                    })
                    .collect::<Vec<_>>();
                num_pastes += pastes.len() as u128;
                write_graphs_to_buffer(&pastes, &mut writer);
            });
        writer.flush().expect("Failed to flush buffer");
        println!("Processed K_class ({} in edges, {} isolated verts) with {} pastes", num_in_edges, num_isolated, num_pastes);
    }
    let elapsed2 = start2.elapsed();
    println!("Processed all K_classes in {:?}", elapsed2);
    Ok(())
}

fn get_k_mappings(G: &Graph, a_nbhd: BitSet, H: &Graph, b_nbhd: BitSet)
 -> impl Iterator<Item=HashMap<u8,u8>>
 // Returns an iterator over all isomorphisms from b_nbhd in H to a_nbhd in G
{
    fn get_K(G: &Graph, a_nbhd: BitSet) -> (Vec<u8>, Vec<(u8, u8)>) {
        let K = G.bitset_to_vec(a_nbhd);
        let mut K_isos = Vec::new();
        let mut K_edges = Vec::new();
        for v in K {
            let v_nbhd = G.neighbors(v) & a_nbhd;
            if v_nbhd == 0 {
                K_isos.push(v);
            } else {
                for u in G.bitset_to_vec(v_nbhd) {
                    if v < u { // to avoid duplicates
                        K_edges.push((v, u));
                    }
                }
            }
        }
        (K_isos, K_edges)
    }
    let (K1_isos, K1_edges) = get_K(H, b_nbhd);
    let (K2_isos, K2_edges) = get_K(G, a_nbhd);
    

    fn all_swapped_permutations(edges: Vec<(u8, u8)>)
     -> impl Iterator<Item = Vec<(u8, u8)>> {
        let num_edges: usize = edges.len();
        edges
            .into_iter()
            .permutations(num_edges) // Iterator over permutations
            .flat_map(move |perm| {
                // For each permutation, return all 2^num_edges swap combinations
                (0..1 << num_edges).map(move |mask| {
                    perm.iter()
                        .enumerate()
                        .map(|(i, &(ref a, ref b))| {
                            if (mask >> i) & 1 == 1 {
                                (b.clone(), a.clone())
                            } else {
                                (a.clone(), b.clone())
                            }
                        })
                        .collect::<Vec<_>>()
                })
            })
    }

    let K2_num_isos = K2_isos.len();
    let K2_iso_perms = K2_isos
        .into_iter()
        .permutations(K2_num_isos)
        .collect::<Vec<_>>();
    let K2_edge_perms = all_swapped_permutations(K2_edges)
        .collect::<Vec<_>>();

    iproduct!(K2_iso_perms, K2_edge_perms)
        .map(move |(K2_isos, K2_edges)| {
            let mut mapping = HashMap::new();
            for (K1_iso, K2_iso) in K1_isos.iter().zip(K2_isos.iter()) {
                mapping.insert(*K1_iso, *K2_iso);
            }
            for (K1_edge, K2_edge) in K1_edges.iter().zip(K2_edges.iter()) {
                mapping.insert(K1_edge.0, K2_edge.0);
                mapping.insert(K1_edge.1, K2_edge.1);
            }
            mapping
        })

}

fn try_paste_together(
    a: u8,
    G: &Graph,
    b: u8,
    H: &Graph,
) -> Vec<Graph> {
    let degree = G.num_vertices();
    let a_nbhd = G.neighbors(a);
    let b_nbhd = H.neighbors(b);
    let K_in_G = G.bitset_to_vec(a_nbhd);
    let K_size = K_in_G.len();
    let A = G.bitset_to_vec(G.anti_neighbors(a));
    let B = H.bitset_to_vec(H.anti_neighbors(b));

    let F_size: usize = 2*degree as usize - K_size;
    let mut F = Graph::new(vec![0; F_size]);

    let mut G_to_F: HashMap<u8, u8> = HashMap::new();
    let mut H_to_F: HashMap<u8, u8> = HashMap::new();
    G_to_F.insert(a, 0);
    H_to_F.insert(b, 1);
    G_to_F.extend(A.iter().enumerate().map(|(i, &v)| (v, i as u8 + 2)));
    H_to_F.extend(B.iter().enumerate().map(|(i, &v)| (v, i as u8 + 2 + A.len() as u8)));
    G_to_F.extend(
        K_in_G.iter().enumerate().map(|(i, &v)| (v, i as u8 + 2 + A.len() as u8 + B.len() as u8))
    );

    assert!(2 + A.len() + B.len() + K_size == F_size);

    F.add_edge(0, 1); // (a,b)
    for (u, v) in (0..G.num_vertices()).tuple_combinations() {
        // add edges from G
        if G.has_edge(u, v) {
            F.add_edge(G_to_F[&u], G_to_F[&v]);
        }
    }
    for v in K_in_G.iter() {
        F.add_edge(G_to_F[&v], 1); // K vertices connected to b
    }
    for (&u, &v) in B.iter().tuple_combinations() {
        // add edges within B
        if H.has_edge(u, v) {
            F.add_edge(H_to_F[&u], H_to_F[&v]);
        }
    }
    for v in B.iter() {
        F.add_edge(0, H_to_F[&v]); // a connected to all vertices in B
    }
    for v in A.iter() {
        F.add_edge(1, G_to_F[&v]); // b connected to all vertices in A
    }

    get_k_mappings(G, a_nbhd, H, b_nbhd)
        .map(|mapping| {
            let mut F_copy = F.clone();
            for &v in B.iter() {
                let v_nbhd = H.neighbors(v) & b_nbhd;
                H.bitset_to_vec(v_nbhd)
                    .iter()
                    .for_each(|&u| {
                        let v_in_F = H_to_F.get(&v).expect("Vertex not found in H_to_F");
                        let u_to_G = mapping.get(&u).expect("Vertex not found in mapping");
                        let u_in_F = G_to_F.get(u_to_G).expect("Vertex not found in G_to_F");
                        F_copy.add_edge(*v_in_F, *u_in_F);
                    });
            }
            F_copy
        })
        .collect::<Vec<Graph>>()
}


#[cfg(test)]
mod tests {
    use super::*; // This allows you to access functions/types from the outer module.

    #[test]
    fn test_mappings() {
        let mut G = Graph::new(vec![0; 8]);
        let a_nbhd = 0b11111111;
        G.add_edge(0, 1);
        G.add_edge(2, 3);

        assert!(get_k_mappings(&G, a_nbhd, &G, a_nbhd).count() == 192);

        get_k_mappings(&G, a_nbhd, &G, a_nbhd)
            .for_each(|mapping| {
                for (u, v) in (0..8).tuple_combinations() {
                    assert!(G.has_edge(u, v) == G.has_edge(mapping[&u], mapping[&v]));
                }
            });
    }
    #[test]
    fn test_mappings2() {
        for i in 1..10 {
            let G = Graph::new(vec![0; i]);
            let a_nbhd = (1 << i) - 1; // all vertices are neighbors
            let i_factorial = (1..=i as u128).product::<u128>();
            assert!(get_k_mappings(&G, a_nbhd, &G, a_nbhd).count() == i_factorial as usize);
        }
    }
}