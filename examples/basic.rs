use spectral_cayley::CayleyGraph;

fn main() {
    for (name, graph) in [
        ("C_8", CayleyGraph::cycle(8)),
        ("K_6", CayleyGraph::complete(6)),
        ("Q_3", CayleyGraph::hypercube(3)),
    ] {
        println!(
            "{name}: n={} regular={} gap={:.4} conservation_ratio={:.4} diameter={:?} expansion={:?}",
            graph.vertex_count(),
            graph.is_regular(),
            graph.spectral_gap(),
            graph.conservation_ratio(),
            graph.diameter(),
            graph.edge_expansion(),
        );
    }
}
