# go-leiden

[![Go Reference](https://pkg.go.dev/badge/github.com/brennhill/go-leiden-distance.svg)](https://pkg.go.dev/github.com/brennhill/go-leiden-distance)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A high-performance, pure Go implementation of the **Leiden Algorithm** for community detection in weighted, undirected graphs.

Based on the landmark paper:
> Traag, V.A., Waltman, L. & van Eck, N.J. **From Louvain to Leiden: guaranteeing well-connected communities.** *Sci Rep* **9**, 5233 (2019). [https://doi.org/10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z)

---

## 💎 Key Features

- **Pure Go**: Zero dependencies, easy to integrate.
- **Improved Connectivity**: Implements the "Refinement" phase to guarantee well-connected communities, solving Louvain's "single-bridge" flaw.
- **Deterministic & Reproducible**: Optional `Seed` parameter ensures consistent results across runs.
- **Multi-Level Optimization**: Efficiently handles large graphs through iterative coarsening (aggregation).
- **Fully Weighted**: Supports weighted edges and correctly handles self-loops generated during aggregation.
- **Resolution Control**: Fine-tune community granularity with the $\gamma$ parameter.

---

## 🧬 How It Works

The Leiden algorithm improves upon the classic Louvain method by introducing a three-phase iterative cycle:

```text
    (Phase 1)          (Phase 2)           (Phase 3)
   Local Move   ──▶   Refinement    ──▶    Aggregate
       │                                       │
       └───────────────────────────────────────┘
                (Repeat until convergence)
```

1.  **Local Move (Modularity Optimization)**: Nodes are moved greedily to neighboring communities to maximize the modularity score.
2.  **Refinement**: Unlike Louvain, Leiden performs a stochastic refinement step *within* the discovered communities. This identifies sub-structures and ensures that the final communities are internally robust and not held together by a single weak bridge.
3.  **Aggregation**: The graph is "coarsened" by collapsing each refined community into a single super-node. The process repeats on this smaller graph until no further modularity gain is possible.

### Visualizing the Bridge Problem
Louvain can merge two dense clusters (A and B) even if they are only connected by a single edge, provided the modularity gain is positive. Leiden's refinement phase detects this "thinness" and keeps them separate or merges them only if they are truly well-integrated.

---

## 🚀 Installation

```bash
go get github.com/brennhill/go-leiden-distance
```

---

## 📖 Usage Guide

```go
package main

import (
    "fmt"
    leiden "github.com/brennhill/go-leiden-distance"
)

func main() {
    // 1. Initialize a new graph
    g := leiden.NewGraph()

    // 2. Build your network (undirected, weighted)
    // Community A
    g.AddEdge("n1", "n2", 1.0)
    g.AddEdge("n2", "n3", 1.0)
    g.AddEdge("n3", "n1", 1.0)

    // Community B
    g.AddEdge("n4", "n5", 1.0)
    g.AddEdge("n5", "n6", 1.0)
    g.AddEdge("n6", "n4", 1.0)

    // The Bridge (thin connection)
    g.AddEdge("n1", "n4", 0.1)

    // 3. Configure and Detect
    cfg := leiden.DefaultConfig()
    cfg.Resolution = 1.0 // Adjust granularity (gamma)
    cfg.Seed = 42        // Ensure reproducible results

    result := leiden.Detect(g, cfg)

    // 4. Inspect Results
    fmt.Printf("Detected %d communities with modularity %.4f\n", 
        result.NumCommunities, result.Modularity)

    for node, commID := range result.Communities {
        fmt.Printf("Node %s is in community %d\n", node, commID)
    }
}
```

---

## ⚙️ Configuration

| Parameter | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `Resolution` | `float64` | `1.0` | Controls community size. $\gamma > 1$ (finer), $\gamma < 1$ (coarser). |
| `MaxIterations`| `int` | `50` | Maximum number of multi-level coarsening cycles. |
| `Seed` | `int64` | `Time` | Seed for randomized node ordering and stochastic refinement. |

---

## 🛠 API Reference

### `NewGraph() *Graph`
Creates an empty adjacency-list based graph.

### `(*Graph) AddEdge(u, v string, weight float64)`
Adds a weighted undirected edge. Self-loops are ignored during input but generated internally during aggregation.

### `(*Graph) AddNode(id string)`
Explicitly adds an isolated node to ensure it appears in the result set.

### `Detect(g *Graph, cfg Config) *Result`
The entry point for community detection. It transforms the string-based graph into an optimized internal representation before running the algorithm.

---

## 🤝 Community & Donation

This project is open to contributions! If you find a bug or have a feature request, please open an issue.

**Where to Donate This Implementation?**
This library is a great candidate for integration into larger Go graph ecosystems:
- **[Gonum/graph](https://github.com/gonum/gonum)**: The premier numerical and scientific library for Go. They currently lack a native Leiden implementation.
- **[Go-Graph](https://github.com/yourbasic/graph)**: A lightweight, performant graph library.

---

## 📜 License

Distributed under the MIT License. See `LICENSE` for more information.
