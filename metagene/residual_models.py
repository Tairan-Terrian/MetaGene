"""Gated feature and graph encoder for SL models."""
from dataclasses import dataclass
import torch
from torch import nn
from torch.nn import functional as F



@dataclass
class ResidualModelConfig:
    hidden_dim: int = 96
    context_dim: int = 24
    dropout: float = 0.15
    graph_names: tuple[str, ...] = ()
    gate_init: float = 0.1
    use_single_effects: bool = False


class GatedGeneEncoder(nn.Module):
    """A shared feature branch plus one optional hop per external graph."""

    def __init__(self, feature_dim, config):
        super().__init__()
        h = config.hidden_dim
        self.graph_names = config.graph_names
        self.dropout = config.dropout
        self.input = nn.Sequential(nn.Linear(feature_dim, h), nn.LayerNorm(h), nn.GELU())
        self.self_branch = nn.Sequential(
            nn.Linear(h, h), nn.GELU(), nn.Dropout(config.dropout), nn.Linear(h, h)
        )
        self.graph_projections = nn.ModuleDict({
            name: nn.Linear(h, h, bias=False) for name in config.graph_names
        })
        self.gate_logits = nn.ParameterDict({
            name: nn.Parameter(torch.logit(torch.tensor(config.gate_init)))
            for name in config.graph_names
        })
        self.norm = nn.LayerNorm(h)

    def forward(self, features, graphs):
        h0 = self.input(features)
        h = h0 + self.self_branch(h0)
        for name in self.graph_names:
            with torch.autocast(device_type=h0.device.type, enabled=False):
                neighbors = torch.sparse.mm(graphs[name], h0.float())
            message = F.gelu(self.graph_projections[name](neighbors))
            message = F.dropout(message, self.dropout, self.training)
            h = h + self.gate_logits[name].sigmoid() * message
        return self.norm(h)

    def gate_values(self):
        return {name: float(value.detach().sigmoid())
                for name, value in self.gate_logits.items()}
