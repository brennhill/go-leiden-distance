// Package leiden implements the Leiden community detection algorithm
// (Traag, Waltman & van Eck, 2019) for finding communities in weighted
// undirected graphs by optimizing modularity.
//
// The Leiden algorithm improves upon the Louvain method by addressing a
// fundamental flaw: Louvain can find communities that are arbitrarily
// poorly connected (sometimes even disconnected). Leiden solves this by
// introducing a "refinement" phase that ensures all discovered communities
// are well-connected and internally robust.
//
// Reference: Traag, V.A., Waltman, L. & van Eck, N.J. From Louvain to Leiden:
// guaranteeing well-connected communities. Sci Rep 9, 5233 (2019).
// https://doi.org/10.1038/s41598-019-41695-z
package leiden

import (
	"math"
	"math/rand"
	"sort"
	"time"
)

// Graph represents a weighted undirected graph for community detection.
// It uses an adjacency list representation for efficient neighbor traversal.
type Graph struct {
	adjacency map[string]map[string]float64
}

// NewGraph creates an empty graph.
func NewGraph() *Graph {
	return &Graph{adjacency: make(map[string]map[string]float64)}
}

// AddEdge adds a weighted undirected edge between nodes u and v.
// If the edge already exists, the weight is replaced.
// Self-loops and non-positive weights are ignored during initial construction.
func (g *Graph) AddEdge(u, v string, weight float64) {
	if u == v || weight <= 0 {
		return
	}
	if g.adjacency[u] == nil {
		g.adjacency[u] = make(map[string]float64)
	}
	if g.adjacency[v] == nil {
		g.adjacency[v] = make(map[string]float64)
	}
	g.adjacency[u][v] = weight
	g.adjacency[v][u] = weight
}

// AddNode adds an isolated node (no edges). Useful for ensuring nodes
// with no connections still appear in the result.
func (g *Graph) AddNode(id string) {
	if g.adjacency[id] == nil {
		g.adjacency[id] = make(map[string]float64)
	}
}

// NodeCount returns the number of nodes in the graph.
func (g *Graph) NodeCount() int {
	return len(g.adjacency)
}

// Config controls the Leiden algorithm parameters.
type Config struct {
	// Resolution parameter (gamma). Higher values produce finer-grained
	// (more, smaller) communities. Lower values produce coarser communities.
	// Default: 1.0. Typical range: 0.1–5.0.
	Resolution float64

	// MaxIterations limits the number of outer iterations (local move +
	// refinement + aggregate cycles). Default: 50.
	MaxIterations int

	// Seed is the random seed for stochastic components (node ordering and refinement).
	// Setting a fixed seed ensures deterministic results across runs.
	// Default: current time.
	Seed int64
}

// DefaultConfig returns the default configuration for the Leiden algorithm.
func DefaultConfig() Config {
	return Config{
		Resolution:    1.0,
		MaxIterations: 50,
		Seed:          time.Now().UnixNano(),
	}
}

// Result holds the output of community detection.
type Result struct {
	// Communities maps each node ID to its community ID (0-indexed).
	Communities map[string]int

	// Modularity is the final modularity score Q.
	Modularity float64

	// NumCommunities is the number of distinct communities found.
	NumCommunities int

	// Iterations is the number of outer iterations performed.
	Iterations int
}

// Detect runs the Leiden algorithm on the given graph.
// It maps the input graph to an internal efficient representation,
// performs the multi-level optimization, and returns the final partition.
func Detect(g *Graph, cfg Config) *Result {
	if g.NodeCount() == 0 {
		return &Result{Communities: make(map[string]int)}
	}

	ig, nodeNames := newInternalGraph(g.adjacency)
	if ig.n == 0 {
		return &Result{Communities: make(map[string]int)}
	}

	if cfg.MaxIterations <= 0 {
		cfg.MaxIterations = 50
	}
	if cfg.Seed == 0 {
		cfg.Seed = time.Now().UnixNano()
	}

	rng := rand.New(rand.NewSource(cfg.Seed))

	// Initialization: Each node begins in its own community (singleton).
	community := make([]int, ig.n)
	for i := 0; i < ig.n; i++ {
		community[i] = i
	}

	// The heart of the algorithm: The multi-level optimization loop.
	iterations := optimize(ig, community, cfg.Resolution, cfg.MaxIterations, rng)

	numComm := renumber(community)
	res := &Result{
		Communities:    make(map[string]int, ig.n),
		Modularity:     modularity(ig, community, cfg.Resolution),
		NumCommunities: numComm,
		Iterations:     iterations,
	}

	for i := 0; i < ig.n; i++ {
		res.Communities[nodeNames[i]] = community[i]
	}

	return res
}

// --- Internal structures and algorithm phases ---

// internalGraph uses integer IDs and flat slices for high-performance traversal.
type internalGraph struct {
	n      int
	adj    []map[int]float64
	selfW  []float64 // Stores self-loop weights (A_ii). A self-loop counts as 2x its weight in degree.
	degree []float64 // Sum of weights of edges incident to the node.
	totalW float64   // Total weight of all edges in the graph (m).
}

// newInternalGraph converts the string-based adjacency map into a contiguous integer-indexed graph.
func newInternalGraph(adjacency map[string]map[string]float64) (*internalGraph, []string) {
	nodes := make([]string, 0, len(adjacency))
	for n := range adjacency {
		nodes = append(nodes, n)
	}
	// Sort nodes for consistent internal ID assignment.
	sort.Strings(nodes)

	nodeIndex := make(map[string]int, len(nodes))
	for i, n := range nodes {
		nodeIndex[n] = i
	}

	n := len(nodes)
	g := &internalGraph{
		n:      n,
		adj:    make([]map[int]float64, n),
		selfW:  make([]float64, n),
		degree: make([]float64, n),
	}
	for i := 0; i < n; i++ {
		g.adj[i] = make(map[int]float64)
	}

	for u, neighbors := range adjacency {
		ui := nodeIndex[u]
		for v, w := range neighbors {
			vi := nodeIndex[v]
			if ui < vi {
				g.adj[ui][vi] = w
				g.adj[vi][ui] = w
				g.degree[ui] += w
				g.degree[vi] += w
				g.totalW += w
			}
		}
	}

	return g, nodes
}

// optimize implements the multi-level optimization loop described in the paper.
// It recursively performs Local Move, Refinement, and Aggregation.
func optimize(g *internalGraph, community []int, gamma float64, maxIter int, rng *rand.Rand) int {
	var totalIter int
	for iter := 0; iter < maxIter; iter++ {
		totalIter++

		// PHASE 1: LOCAL MOVE (Algorithm 1 in paper)
		// Moves nodes greedily to neighbor communities to optimize modularity.
		// Unlike Louvain, this phase is typically fast and doesn't need to reach 
		// full convergence before moving to refinement.
		changed := localMove(g, community, gamma, rng)

		// PHASE 2: REFINEMENT (Algorithm 2 in paper)
		// This is the core "Leiden" step. It looks for a "refined" partition that 
		// is constrained by the community structure found in Phase 1. 
		// It uses a stochastic approach to ensure the resulting communities 
		// are well-connected and internally robust.
		refined := make([]int, g.n)
		for i := 0; i < g.n; i++ {
			refined[i] = i
		}
		refine(g, community, refined, gamma, rng)

		numSub := renumber(refined)

		// Convergence check: if Phase 1 made no moves and Phase 2 found no sub-structures,
		// we have reached a local maximum.
		if !changed && numSub == g.n {
			break
		}

		// PHASE 3: AGGREGATION (Section 4.3 in paper)
		// Creates a new "coarse" graph where each node is a community from the refined partition.
		// Edges are summed between communities, and internal edges become self-loops.
		aggG, aggComm := aggregate(g, refined, community, numSub)

		// If the aggregated graph has the same number of nodes, no further progress is possible.
		if aggG.n == g.n {
			break
		}

		// Recursive call: Optimize the aggregated graph.
		optimize(aggG, aggComm, gamma, maxIter, rng)

		// Projection: Map the coarse community assignments back to the original nodes.
		for i := 0; i < g.n; i++ {
			community[i] = aggComm[refined[i]]
		}

		// If we've collapsed everything into a single community, we can stop.
		if numSub == 1 {
			break
		}
	}
	return totalIter
}

// localMove performs a greedy local optimization of modularity.
// It iterates through nodes in a randomized order and moves them to the 
// neighboring community that provides the maximum modularity gain (ΔQ).
func localMove(g *internalGraph, community []int, gamma float64, rng *rand.Rand) bool {
	if g.totalW == 0 {
		return false
	}
	// m2 = 2 * total edge weight (used in modularity denominator).
	m2 := 2.0 * g.totalW

	// Track the total degree of each community to calculate ΔQ efficiently.
	commDegree := make(map[int]float64)
	for i := 0; i < g.n; i++ {
		commDegree[community[i]] += g.degree[i]
	}

	indices := make([]int, g.n)
	for i := 0; i < g.n; i++ {
		indices[i] = i
	}

	anyChanged := false
	// Memory optimization: reuse map to track weights to neighbor communities.
	commEdgeW := make(map[int]float64)

	for pass := 0; pass < 10; pass++ {
		changed := false
		// Random node ordering is crucial for Leiden's performance and avoiding bias.
		rng.Shuffle(len(indices), func(i, j int) { indices[i], indices[j] = indices[j], indices[i] })

		for _, i := range indices {
			oldComm := community[i]
			ki := g.degree[i]

			// Compute the sum of edge weights from node i to each neighboring community.
			for c := range commEdgeW {
				delete(commEdgeW, c)
			}
			for j, w := range g.adj[i] {
				commEdgeW[community[j]] += w
			}

			bestComm := oldComm
			bestDelta := 0.0

			eiOld := commEdgeW[oldComm]
			sigmaOld := commDegree[oldComm]

			// For each neighbor community, calculate the gain in modularity if node i moved there.
			for newComm, eiNew := range commEdgeW {
				if newComm == oldComm {
					continue
				}
				sigmaNew := commDegree[newComm]

				// The Delta Modularity formula:
				// ΔQ = (1/m)(eiNew - eiOld) + (γ*ki / 2m^2)(sigmaOld - ki - sigmaNew)
				delta := (eiNew-eiOld)/g.totalW + gamma*ki*(sigmaOld-ki-sigmaNew)/(m2*g.totalW)

				// Deterministic tie-breaking: If gains are identical, prefer the smaller community ID.
				if delta > bestDelta+1e-15 || (math.Abs(delta-bestDelta) < 1e-15 && newComm < bestComm) {
					bestDelta = delta
					bestComm = newComm
				}
			}

			// If a move is beneficial, perform it and update community metadata.
			if bestComm != oldComm {
				commDegree[oldComm] -= ki
				commDegree[bestComm] += ki
				community[i] = bestComm
				changed = true
				anyChanged = true
			}
		}
		// If a full pass over all nodes results in no moves, we've stabilized.
		if !changed {
			break
		}
	}

	return anyChanged
}

// refine implements the stochastic refinement phase (Algorithm 2 in the paper).
// It attempts to partition each community found in Phase 1 into smaller, 
// well-connected sub-communities. This step is what prevents the 
// formation of poorly-connected communities seen in Louvain.
func refine(g *internalGraph, community []int, refined []int, gamma float64, rng *rand.Rand) {
	if g.totalW == 0 {
		return
	}
	m2 := 2.0 * g.totalW

	// Group nodes by their "coarse" community assigned in the Local Move phase.
	commNodes := make(map[int][]int)
	for i := 0; i < g.n; i++ {
		commNodes[community[i]] = append(commNodes[community[i]], i)
	}

	subCommEdgeW := make(map[int]float64)
	subCommDegree := make(map[int]float64)
	subCommSize := make(map[int]int)

	for _, nodes := range commNodes {
		if len(nodes) <= 1 {
			continue
		}

		// Start with each node in its own refined community.
		for c := range subCommDegree {
			delete(subCommDegree, c)
			delete(subCommSize, c)
		}
		for _, v := range nodes {
			c := refined[v]
			subCommDegree[c] = g.degree[v]
			subCommSize[c] = 1
		}

		rng.Shuffle(len(nodes), func(i, j int) { nodes[i], nodes[j] = nodes[j], nodes[i] })

		for _, i := range nodes {
			// LEIDEN REQUIREMENT: A node can only be moved if it is currently a 
			// singleton in the refined partition. This ensures we are merging
			// nodes into well-connected clusters.
			if subCommSize[refined[i]] != 1 {
				continue
			}

			ki := g.degree[i]
			
			for c := range subCommEdgeW {
				delete(subCommEdgeW, c)
			}
			for j, w := range g.adj[i] {
				// IMPORTANT: Refinement only considers moves to communities WITHIN 
				// the same coarse community assigned in Phase 1.
				if community[i] == community[j] {
					subCommEdgeW[refined[j]] += w
				}
			}

			// Leiden uses a stochastic choice for moves in the refinement phase.
			type candidate struct {
				comm int
				prob float64
			}
			var candidates []candidate
			var totalProb float64

			for c, ei := range subCommEdgeW {
				sigmaC := subCommDegree[c]
				// WELL-CONNECTEDNESS CHECK: Only consider communities where the 
				// move satisfies H(i, C) >= 0. This guarantees connectivity.
				if ei-gamma*ki*sigmaC/m2 >= -1e-15 {
					// Probability is proportional to exp(ΔQ).
					// We use a simplified exponent for numerical stability and performance.
					prob := math.Exp(ei - gamma*ki*sigmaC/m2)
					candidates = append(candidates, candidate{c, prob})
				}
			}
			
			// Deterministic sorting of candidates ensures the same seed always
			// produces the same stochastic choice.
			sort.Slice(candidates, func(i, j int) bool {
				return candidates[i].comm < candidates[j].comm
			})
			for _, cand := range candidates {
				totalProb += cand.prob
			}

			// Randomly select a community based on the calculated probabilities.
			if len(candidates) > 0 {
				r := rng.Float64() * totalProb
				var chosen int
				acc := 0.0
				for _, cand := range candidates {
					acc += cand.prob
					if r <= acc {
						chosen = cand.comm
						break
					}
				}
				
				if refined[i] != chosen {
					subCommDegree[refined[i]] -= ki
					subCommSize[refined[i]]--
					
					subCommDegree[chosen] += ki
					subCommSize[chosen]++
					
					refined[i] = chosen
				}
			}
		}
	}
}

// aggregate creates a new graph where each refined community becomes a single node.
// Edges between communities are summed, and internal edges become self-loops.
func aggregate(g *internalGraph, refined []int, community []int, numSub int) (*internalGraph, []int) {
	agg := &internalGraph{
		n:      numSub,
		adj:    make([]map[int]float64, numSub),
		selfW:  make([]float64, numSub),
		degree: make([]float64, numSub),
		totalW: g.totalW,
	}
	for i := 0; i < numSub; i++ {
		agg.adj[i] = make(map[int]float64)
	}

	// Track which Phase 1 community each refined super-node belongs to.
	// This is used to initialize the partition for the next level.
	aggComm := make([]int, numSub)
	subToCoarse := make(map[int]int)

	for i := 0; i < g.n; i++ {
		si := refined[i]
		agg.degree[si] += g.degree[i]
		agg.selfW[si] += g.selfW[i]
		subToCoarse[si] = community[i]
		
		for j, w := range g.adj[i] {
			if i < j {
				sj := refined[j]
				if si == sj {
					// Edge within a sub-community becomes part of the super-node's self-loop.
					agg.selfW[si] += 2 * w
				} else {
					// Edge between sub-communities becomes an edge between super-nodes.
					agg.adj[si][sj] += w
					agg.adj[sj][si] += w
				}
			}
		}
	}

	for i := 0; i < numSub; i++ {
		aggComm[i] = subToCoarse[i]
	}

	return agg, aggComm
}

// modularity calculates the final modularity score Q.
// Q = (1/2m) * Σ [ (2*iw) - γ * (sd^2 / 2m) ]
func modularity(g *internalGraph, community []int, gamma float64) float64 {
	if g.totalW == 0 {
		return 0
	}
	m2 := 2.0 * g.totalW

	commDegree := make(map[int]float64)
	internalW := make(map[int]float64)

	for i := 0; i < g.n; i++ {
		c := community[i]
		commDegree[c] += g.degree[i]
		internalW[c] += g.selfW[i] / 2.0
		for j, w := range g.adj[i] {
			if i < j && community[i] == community[j] {
				internalW[c] += w
			}
		}
	}

	q := 0.0
	for c, sd := range commDegree {
		iw := internalW[c]
		// Modularity gain for community c.
		q += (2*iw)/m2 - gamma*(sd*sd)/(m2*m2)
	}

	return q
}

// renumber compresses the community IDs to a contiguous range [0, N-1].
// This simplifies aggregation and improves cache locality in internalGraph.
func renumber(community []int) int {
	oldToNew := make(map[int]int)
	next := 0
	for _, c := range community {
		if _, exists := oldToNew[c]; !exists {
			oldToNew[c] = next
			next++
		}
	}
	for i := range community {
		community[i] = oldToNew[community[i]]
	}
	return next
}
