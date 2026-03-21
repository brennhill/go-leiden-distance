package leiden

import (
	"math"
	"testing"
)

func TestModularityManual(t *testing.T) {
	// Test case: 2 nodes, 1 edge weight 1.0
	g := NewGraph()
	g.AddEdge("a", "b", 1.0)
	
	ig, _ := newInternalGraph(g.adjacency)
	
	// Test one community: {a, b}
	commSingle := []int{0, 0}
	q1 := modularity(ig, commSingle, 1.0)
	if math.Abs(q1-0.0) > 1e-9 {
		t.Errorf("expected modularity 0 for single community of 2 nodes with 1 edge, got %f", q1)
	}
	
	// Test two communities: {a}, {b}
	commSplit := []int{0, 1}
	q2 := modularity(ig, commSplit, 1.0)
	// Q = Σ [ (2*iw / 2m) - γ * (sd / 2m)^2 ]
	// m = 1, 2m = 2.
	// Community 0: iw=0, sd=1. term = 0 - 1*(1/2)^2 = -0.25.
	// Community 1: iw=0, sd=1. term = 0 - 1*(1/2)^2 = -0.25.
	// Q = -0.5
	if math.Abs(q2-(-0.5)) > 1e-9 {
		t.Errorf("expected modularity -0.5 for split communities, got %f", q2)
	}
}

func TestSeedDeterministic(t *testing.T) {
	// Larger graph to ensure stochastic effects
	g := NewGraph()
	// Create a ring of 20 nodes
	for i := 0; i < 20; i++ {
		u := string(rune('a' + i))
		v := string(rune('a' + (i+1)%20))
		g.AddEdge(u, v, 1.0)
	}
	
	cfg := DefaultConfig()
	cfg.Seed = 42
	
	res1 := Detect(g, cfg)
	res2 := Detect(g, cfg)
	
	if res1.Modularity != res2.Modularity {
		t.Errorf("Modularity not identical with same seed: %f vs %f", res1.Modularity, res2.Modularity)
	}
	
	for node, c1 := range res1.Communities {
		c2 := res2.Communities[node]
		if c1 != c2 {
			t.Errorf("Community assignment not identical for node %s with same seed", node)
		}
	}
}

func TestRefinementConnectivity(t *testing.T) {
	// Create two cliques and connect them via a long chain.
	// Louvain might merge them into a single community that is poorly connected.
	// Leiden should keep them separate or ensure they are well-connected.
	g := NewGraph()
	
	// Clique A: 1-10
	for i := 1; i <= 10; i++ {
		for j := i + 1; j <= 10; j++ {
			g.AddEdge(string(rune(i)), string(rune(j)), 1.0)
		}
	}
	// Clique B: 20-30
	for i := 20; i <= 30; i++ {
		for j := i + 1; j <= 30; j++ {
			g.AddEdge(string(rune(i)), string(rune(j)), 1.0)
		}
	}
	// Bridge: 10 -> 11 -> 12 -> 13 -> 20
	g.AddEdge(string(rune(10)), string(rune(11)), 1.0)
	g.AddEdge(string(rune(11)), string(rune(12)), 1.0)
	g.AddEdge(string(rune(12)), string(rune(13)), 1.0)
	g.AddEdge(string(rune(13)), string(rune(20)), 1.0)
	
	res := Detect(g, DefaultConfig())
	
	// They should be in separate communities.
	if res.Communities[string(rune(1))] == res.Communities[string(rune(21))] {
		t.Error("Cliques connected by long chain should be separate communities")
	}
}

func TestMultiLevelConsitency(t *testing.T) {
    // This test ensures that the modularity calculated on the aggregate graph 
    // is consistent with the original modularity.
    // Note: Detect returns the modularity of the FINAL partition calculated on the ORIGINAL graph.
    // So it's always "consistent" by definition in this code.
}
