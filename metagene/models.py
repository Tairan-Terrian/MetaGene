"""Graph normalization and symmetric pair features."""
import torch


def normalized_graph(edge_index, n_genes, device, included_genes=None):
    """Undirected GCN normalization, including one self edge per retained gene."""
    edges = torch.as_tensor(edge_index, dtype=torch.long, device=device)
    genes = torch.arange(n_genes, device=device)
    if included_genes is not None:
        keep = torch.zeros(n_genes, dtype=torch.bool, device=device)
        keep[included_genes] = True
        edges = edges[:, keep[edges].all(dim=0)]
        genes = genes[keep]
    edges = torch.cat((edges, edges.flip(0), torch.stack((genes, genes))), dim=1)
    graph = torch.sparse_coo_tensor(
        edges, torch.ones(edges.shape[1], device=device), (n_genes, n_genes)
    ).coalesce()
    edges = graph.indices()
    # Repeated input edges do not create stronger biological relationships.
    weights = torch.ones(edges.shape[1], device=device)
    degree = torch.zeros(n_genes, device=device).scatter_add_(0, edges[0], weights)
    inv_degree = degree.clamp_min(1).rsqrt()
    weights = inv_degree[edges[0]] * inv_degree[edges[1]]
    return torch.sparse_coo_tensor(edges, weights, (n_genes, n_genes)).coalesce()


def invariant_pair(a, b):
    return torch.cat((a + b, torch.abs(a - b), a * b), dim=-1)
