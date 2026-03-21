package leiden

import (
	"fmt"
	"math"
	"sort"
	"testing"
)

// helper: build a fully connected clique among the given nodes with the given weight.
func buildClique(nodes []string, weight float64) []struct{ u, v string; w float64 } {
	var edges []struct{ u, v string; w float64 }
	for i := 0; i < len(nodes); i++ {
		for j := i + 1; j < len(nodes); j++ {
			edges = append(edges, struct{ u, v string; w float64 }{nodes[i], nodes[j], weight})
		}
	}
	return edges
}

func graphFromCliques(cliques ...[]struct{ u, v string; w float64 }) *Graph {
	g := NewGraph()
	for _, clique := range cliques {
		for _, e := range clique {
			g.AddEdge(e.u, e.v, e.w)
		}
	}
	return g
}

func countCommunities(r *Result) int {
	return r.NumCommunities
}

func allSameCommunity(r *Result, nodes []string) bool {
	if len(nodes) == 0 {
		return true
	}
	c := r.Communities[nodes[0]]
	for _, n := range nodes[1:] {
		if r.Communities[n] != c {
			return false
		}
	}
	return true
}

func differentCommunities(r *Result, groupA, groupB []string) bool {
	if len(groupA) == 0 || len(groupB) == 0 {
		return true
	}
	return r.Communities[groupA[0]] != r.Communities[groupB[0]]
}

func communityMembers(r *Result) map[int][]string {
	groups := make(map[int][]string)
	for node, c := range r.Communities {
		groups[c] = append(groups[c], node)
	}
	for _, members := range groups {
		sort.Strings(members)
	}
	return groups
}

func TestTwoDisconnectedCliques(t *testing.T) {
	groupA := []string{"a1", "a2", "a3", "a4", "a5"}
	groupB := []string{"b1", "b2", "b3", "b4", "b5"}

	g := graphFromCliques(buildClique(groupA, 1.0), buildClique(groupB, 1.0))
	result := Detect(g, DefaultConfig())

	if countCommunities(result) != 2 {
		t.Errorf("expected 2 communities, got %d", countCommunities(result))
	}
	if !allSameCommunity(result, groupA) {
		t.Error("group A nodes should be in the same community")
	}
	if !allSameCommunity(result, groupB) {
		t.Error("group B nodes should be in the same community")
	}
	if !differentCommunities(result, groupA, groupB) {
		t.Error("groups A and B should be in different communities")
	}
	if result.Modularity <= 0 {
		t.Errorf("modularity should be positive, got %f", result.Modularity)
	}
}

func TestTwoCliquesWithBridge(t *testing.T) {
	// Two groups of 5 nodes, fully connected within each, one edge between them.
	// Connected components would merge these; Leiden should keep them separate.
	groupA := []string{"a1", "a2", "a3", "a4", "a5"}
	groupB := []string{"b1", "b2", "b3", "b4", "b5"}

	g := graphFromCliques(buildClique(groupA, 1.0), buildClique(groupB, 1.0))
	g.AddEdge("a1", "b1", 1.0)

	result := Detect(g, DefaultConfig())

	if countCommunities(result) < 2 {
		t.Errorf("expected at least 2 communities (bridge should not merge cliques), got %d", countCommunities(result))
	}
	if !allSameCommunity(result, groupA) {
		t.Error("group A nodes should be in the same community")
	}
	if !allSameCommunity(result, groupB) {
		t.Error("group B nodes should be in the same community")
	}
	if !differentCommunities(result, groupA, groupB) {
		t.Error("groups A and B should be in different communities despite bridge edge")
	}
}

func TestSingleClique(t *testing.T) {
	nodes := []string{"n1", "n2", "n3", "n4", "n5"}
	g := graphFromCliques(buildClique(nodes, 1.0))

	result := Detect(g, DefaultConfig())

	if countCommunities(result) != 1 {
		t.Errorf("expected 1 community for a single clique, got %d", countCommunities(result))
	}
	if !allSameCommunity(result, nodes) {
		t.Error("all nodes should be in the same community")
	}
}

func TestStarGraph(t *testing.T) {
	g := NewGraph()
	var leaves []string
	for i := 0; i < 10; i++ {
		leaf := fmt.Sprintf("leaf%d", i)
		leaves = append(leaves, leaf)
		g.AddEdge("center", leaf, 1.0)
	}

	// At high resolution, the star should split.
	result := Detect(g, Config{Resolution: 2.0, MaxIterations: 50})

	if countCommunities(result) < 2 {
		t.Errorf("expected star graph to split at gamma=2.0, got %d communities", countCommunities(result))
	}
}

func TestWeightedEdges(t *testing.T) {
	groupA := []string{"a1", "a2", "a3", "a4", "a5"}
	groupB := []string{"b1", "b2", "b3", "b4", "b5"}

	g := graphFromCliques(buildClique(groupA, 5.0), buildClique(groupB, 5.0))
	// Light cross-group edges
	g.AddEdge("a1", "b1", 1.0)
	g.AddEdge("a2", "b2", 1.0)
	g.AddEdge("a3", "b3", 1.0)

	result := Detect(g, DefaultConfig())

	if countCommunities(result) < 2 {
		t.Errorf("expected at least 2 communities, got %d", countCommunities(result))
	}
	if !allSameCommunity(result, groupA) {
		t.Error("group A nodes should be in the same community")
	}
	if !allSameCommunity(result, groupB) {
		t.Error("group B nodes should be in the same community")
	}
	if !differentCommunities(result, groupA, groupB) {
		t.Error("groups should be separate despite light cross edges")
	}
}

func TestEmptyGraph(t *testing.T) {
	g := NewGraph()
	result := Detect(g, DefaultConfig())

	if len(result.Communities) != 0 {
		t.Errorf("expected 0 communities for empty graph, got %d", len(result.Communities))
	}
	if result.Modularity != 0 {
		t.Errorf("expected 0 modularity, got %f", result.Modularity)
	}
}

func TestResolutionParameter(t *testing.T) {
	g := NewGraph()
	var groups [][]string
	for gi := 0; gi < 4; gi++ {
		var group []string
		for i := 0; i < 3; i++ {
			group = append(group, fmt.Sprintf("g%d_n%d", gi, i))
		}
		groups = append(groups, group)
		for _, e := range buildClique(group, 2.0) {
			g.AddEdge(e.u, e.v, e.w)
		}
	}
	// Dense cross-group edges
	for gi := 0; gi < 3; gi++ {
		for i := 0; i < 3; i++ {
			g.AddEdge(groups[gi][i], groups[gi+1][i], 1.5)
		}
	}

	resultLow := Detect(g, Config{Resolution: 0.1, MaxIterations: 50})
	resultHigh := Detect(g, Config{Resolution: 5.0, MaxIterations: 50})

	commLow := countCommunities(resultLow)
	commHigh := countCommunities(resultHigh)

	t.Logf("gamma=0.1: %d communities, gamma=5.0: %d communities", commLow, commHigh)

	if commHigh <= commLow {
		t.Errorf("higher gamma should produce more communities: low=%d, high=%d", commLow, commHigh)
	}
}

func TestSingleNode(t *testing.T) {
	g := NewGraph()
	g.AddNode("alone")

	result := Detect(g, DefaultConfig())

	if len(result.Communities) != 1 {
		t.Errorf("expected 1 node, got %d", len(result.Communities))
	}
	if countCommunities(result) != 1 {
		t.Errorf("expected 1 community, got %d", countCommunities(result))
	}
}

func TestIsolatedNodes(t *testing.T) {
	g := NewGraph()
	g.AddNode("x")
	g.AddNode("y")
	g.AddNode("z")

	result := Detect(g, DefaultConfig())

	if len(result.Communities) != 3 {
		t.Errorf("expected 3 nodes, got %d", len(result.Communities))
	}
	if countCommunities(result) != 3 {
		t.Errorf("expected 3 communities for isolated nodes, got %d", countCommunities(result))
	}
}

func TestModularityPositive(t *testing.T) {
	groupA := []string{"a1", "a2", "a3", "a4", "a5"}
	groupB := []string{"b1", "b2", "b3", "b4", "b5"}
	g := graphFromCliques(buildClique(groupA, 1.0), buildClique(groupB, 1.0))

	result := Detect(g, DefaultConfig())

	if result.Modularity <= 0 {
		t.Errorf("expected positive modularity, got %f", result.Modularity)
	}
	if result.Modularity > 1.0 || math.IsNaN(result.Modularity) {
		t.Errorf("modularity out of range: %f", result.Modularity)
	}
}

func TestDeterministic(t *testing.T) {
	groupA := []string{"a1", "a2", "a3", "a4", "a5"}
	groupB := []string{"b1", "b2", "b3", "b4", "b5"}
	g := graphFromCliques(buildClique(groupA, 1.0), buildClique(groupB, 1.0))
	g.AddEdge("a1", "b1", 1.0)

	result1 := Detect(g, DefaultConfig())
	result2 := Detect(g, DefaultConfig())

	for node, c1 := range result1.Communities {
		c2 := result2.Communities[node]
		if c1 != c2 {
			t.Errorf("non-deterministic: node %s got community %d then %d", node, c1, c2)
			break
		}
	}
	if result1.Modularity != result2.Modularity {
		t.Errorf("non-deterministic modularity: %f then %f", result1.Modularity, result2.Modularity)
	}
}

func TestSelfLoopIgnored(t *testing.T) {
	g := NewGraph()
	g.AddEdge("a", "a", 5.0) // self-loop
	g.AddEdge("a", "b", 1.0)

	result := Detect(g, DefaultConfig())

	if len(result.Communities) != 2 {
		t.Errorf("expected 2 nodes, got %d", len(result.Communities))
	}
}

func TestCommunityMembersHelper(t *testing.T) {
	groupA := []string{"a1", "a2", "a3"}
	groupB := []string{"b1", "b2", "b3"}
	g := graphFromCliques(buildClique(groupA, 1.0), buildClique(groupB, 1.0))

	result := Detect(g, DefaultConfig())
	members := communityMembers(result)

	totalNodes := 0
	for _, m := range members {
		totalNodes += len(m)
	}
	if totalNodes != 6 {
		t.Errorf("expected 6 total nodes in members, got %d", totalNodes)
	}
}
