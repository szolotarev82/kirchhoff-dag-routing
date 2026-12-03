package main

import (
	"container/heap"
	"fmt"
	"math"
	"time"

	"gonum.org/v1/gonum/mat"
)

// Edge represents a directed link in a DAG routing network.
type Edge struct {
	From, To int
	Capacity float64 // Max bandwidth C_i (Gbps)
	BaseTime float64 // Free-flow latency t_i (ms)
}

// Network represents a directed acyclic graph (DAG) for flow optimization.
type Network struct {
	NumNodes int
	Edges    []Edge
	C, T     []float64
	Beta     float64
	AdjOut   [][]int
}

// NewNetwork initializes the DAG and precomputes adjacency lists.
func NewNetwork(numNodes int, edges []Edge, beta float64) *Network {
	c := make([]float64, len(edges))
	t := make([]float64, len(edges))
	adj := make([][]int, numNodes)
	for i, e := range edges {
		c[i] = e.Capacity
		t[i] = e.BaseTime
		adj[e.From] = append(adj[e.From], i)
	}
	return &Network{
		NumNodes: numNodes,
		Edges:    edges,
		C:        c,
		T:        t,
		Beta:     beta,
		AdjOut:   adj,
	}
}

// BuildBridgeDAG constructs a 6-node DAG with two directional cross-edges (bridges):
// Source (0) -> R1 (1), R3 (3) -> R2 (2), R4 (4) -> Sink (5)
// Cross-edges: R1 -> R3 (edge 2) and R2 -> R4 (edge 5).
func BuildBridgeDAG() *Network {
	edges := []Edge{
		{0, 1, 130.0, 3.0},  // 0: S -> R1 (fast & wide upper entry)
		{0, 3, 130.0, 12.0}, // 1: S -> R3 (slower lower entry)
		{1, 3, 80.0, 2.0},   // 2: R1 -> R3 (CROSS-EDGE 1: offloads R1 -> R2 bottleneck)
		{1, 2, 70.0, 6.0},   // 3: R1 -> R2 (narrow upper transit)
		{3, 4, 130.0, 4.0},  // 4: R3 -> R4 (wide lower transit)
		{2, 4, 65.0, 2.0},   // 5: R2 -> R4 (CROSS-EDGE 2: should drop to 0 in optimum)
		{2, 5, 120.0, 4.0},  // 6: R2 -> T  (upper exit)
		{4, 5, 100.0, 4.0},  // 7: R4 -> T  (lower exit bottleneck)
	}
	return NewNetwork(6, edges, 10.0)
}

// initTopologicalFlow computes a strictly feasible initial flow (0 <= f_i < C_i)
// by splitting node inflows proportionally to outgoing capacities in topological order.
func (net *Network) initTopologicalFlow(IExt []float64) []float64 {
	n := net.NumNodes
	inDeg := make([]int, n)
	for _, e := range net.Edges {
		inDeg[e.To]++
	}

	var queue []int
	for v := 0; v < n; v++ {
		if inDeg[v] == 0 {
			queue = append(queue, v)
		}
	}

	nodeFlow := append([]float64(nil), IExt...)
	f := make([]float64, len(net.Edges))

	for len(queue) > 0 {
		u := queue[0]
		queue = queue[1:]

		if nodeFlow[u] > 0 && len(net.AdjOut[u]) > 0 {
			var sumCap float64
			for _, eIdx := range net.AdjOut[u] {
				sumCap += net.C[eIdx]
			}
			for _, eIdx := range net.AdjOut[u] {
				flow := nodeFlow[u] * (net.C[eIdx] / sumCap)
				f[eIdx] = flow
				nodeFlow[net.Edges[eIdx].To] += flow
			}
		}

		for _, eIdx := range net.AdjOut[u] {
			v := net.Edges[eIdx].To
			inDeg[v]--
			if inDeg[v] == 0 {
				queue = append(queue, v)
			}
		}
	}
	return f
}

// DelayFunc computes total network delay: sum( t_i * f_i + beta * f_i / (C_i - f_i) ).
func (net *Network) DelayFunc(f []float64) float64 {
	var sum float64
	for i, flow := range f {
		if flow >= net.C[i]-1e-7 || flow < -1e-9 {
			return math.Inf(1)
		}
		sum += net.T[i]*flow + net.Beta*(flow/(net.C[i]-flow))
	}
	return sum
}

// DelayDeriv computes partial derivative dD/df_i = t_i + beta * C_i / (C_i - f_i)^2.
func (net *Network) DelayDeriv(f []float64) []float64 {
	d := make([]float64, len(f))
	for i, flow := range f {
		rem := math.Max(net.C[i]-flow, 1e-6)
		d[i] = net.T[i] + net.Beta*net.C[i]/(rem*rem)
	}
	return d
}

// MaxUtilization returns peak link utilization (%).
func (net *Network) MaxUtilization(f []float64) float64 {
	var maxU float64
	for i, flow := range f {
		if u := (flow / net.C[i]) * 100.0; u > maxU {
			maxU = u
		}
	}
	return maxU
}

// MaxKirchhoffResidual checks Kirchhoff's 1st law: max_v |(A * f)_v - IExt_v|.
func (net *Network) MaxKirchhoffResidual(f, IExt []float64) float64 {
	balance := make([]float64, net.NumNodes)
	for i, e := range net.Edges {
		balance[e.From] += f[i]
		balance[e.To] -= f[i]
	}
	var maxErr float64
	for v := 0; v < net.NumNodes; v++ {
		if err := math.Abs(balance[v] - IExt[v]); err > maxErr {
			maxErr = err
		}
	}
	return maxErr
}

// solveKirchhoff solves (A * diag(G) * A^T) * U = IExt and returns nodal potentials U and currents phi.
func (net *Network) solveKirchhoff(G, IExt []float64) ([]float64, []float64, error) {
	n := net.NumNodes
	Y := mat.NewDense(n, n, nil)
	for j, e := range net.Edges {
		g := G[j]
		Y.Set(e.From, e.From, Y.At(e.From, e.From)+g)
		Y.Set(e.To, e.To, Y.At(e.To, e.To)+g)
		Y.Set(e.From, e.To, Y.At(e.From, e.To)-g)
		Y.Set(e.To, e.From, Y.At(e.To, e.From)-g)
	}

	red := n - 1
	var URed mat.VecDense
	if err := URed.SolveVec(Y.Slice(0, red, 0, red), mat.NewVecDense(red, IExt[:red])); err != nil {
		return nil, nil, err
	}

	U := make([]float64, n)
	for i := 0; i < red; i++ {
		U[i] = URed.AtVec(i)
	}

	phi := make([]float64, len(net.Edges))
	for j, e := range net.Edges {
		phi[j] = G[j] * (U[e.From] - U[e.To])
	}
	return U, phi, nil
}

// lineSearchDAG computes exact alpha_max so f + alpha*(phi - f) stays in [0, C_i)
// even when phi_i < 0 on cross-edges, preserving Kirchhoff's 1st law strictly.
func (net *Network) lineSearchDAG(f, dir []float64) float64 {
	alphaMax := 1.0
	for i := range f {
		if dir[i] > 1e-12 {
			alphaMax = math.Min(alphaMax, (0.9999*net.C[i]-f[i])/dir[i])
		} else if dir[i] < -1e-12 {
			alphaMax = math.Min(alphaMax, -f[i]/dir[i])
		}
	}

	a, b := 0.0, math.Max(0.0, alphaMax)
	gr := (math.Sqrt(5) + 1) / 2
	fTest := make([]float64, len(f))

	for iter := 0; iter < 35; iter++ {
		c := b - (b-a)/gr
		d := a + (b-a)/gr
		for i := range f {
			fTest[i] = f[i] + c*dir[i]
		}
		dc := net.DelayFunc(fTest)
		for i := range f {
			fTest[i] = f[i] + d*dir[i]
		}
		dd := net.DelayFunc(fTest)
		if dc < dd {
			b = d
		} else {
			a = c
		}
	}
	return (a + b) / 2
}

// Dijkstra priority queue for OSPF & Frank-Wolfe (limit k = 1.0)
type item struct {
	node int
	dist float64
}
type pq []item

func (p pq) Len() int           { return len(p) }
func (p pq) Less(i, j int) bool { return p[i].dist < p[j].dist }
func (p pq) Swap(i, j int)      { p[i], p[j] = p[j], p[i] }
func (p *pq) Push(x any)        { *p = append(*p, x.(item)) }
func (p *pq) Pop() any {
	old := *p
	n := len(old)
	it := old[n-1]
	*p = old[:n-1]
	return it
}

func (net *Network) dijkstra(weights []float64, src, sink int, demand float64) []float64 {
	phi := make([]float64, len(net.Edges))
	dist := make([]float64, net.NumNodes)
	pNode := make([]int, net.NumNodes)
	pEdge := make([]int, net.NumNodes)
	for i := range dist {
		dist[i] = math.Inf(1)
		pNode[i] = -1
		pEdge[i] = -1
	}
	dist[src] = 0
	h := &pq{{src, 0}}
	heap.Init(h)

	for h.Len() > 0 {
		curr := heap.Pop(h).(item)
		if curr.dist > dist[curr.node] {
			continue
		}
		if curr.node == sink {
			break
		}
		for _, eIdx := range net.AdjOut[curr.node] {
			v := net.Edges[eIdx].To
			if nd := curr.dist + weights[eIdx]; nd < dist[v] {
				dist[v] = nd
				pNode[v] = curr.node
				pEdge[v] = eIdx
				heap.Push(h, item{v, nd})
			}
		}
	}
	for curr := sink; curr != src; curr = pNode[curr] {
		phi[pEdge[curr]] += demand
	}
	return phi
}

// RunFrankWolfe corresponds to the combinatorial limit k = 1.0 (all-or-nothing shortest path).
func (net *Network) RunFrankWolfe(IExt []float64, demand, tol float64, maxIter int) ([]float64, int, time.Duration) {
	start := time.Now()
	m := len(net.Edges)
	f := net.initTopologicalFlow(IExt)
	dir := make([]float64, m)
	iters := 0

	for iter := 0; iter < maxIter; iter++ {
		iters = iter + 1
		dD := net.DelayDeriv(f)
		phi := net.dijkstra(dD, 0, net.NumNodes-1, demand)
		var slope float64
		for i := 0; i < m; i++ {
			dir[i] = phi[i] - f[i]
			slope += dir[i] * dD[i]
		}
		if math.Abs(slope)/net.DelayFunc(f) < tol {
			break
		}
		alpha := net.lineSearchDAG(f, dir)
		for i := 0; i < m; i++ {
			f[i] += alpha * dir[i]
		}
	}
	return f, iters, time.Since(start)
}

// RunGeneralizedKirchhoff implements G_i = f_i / (dD/df_i)^(1 / (k - 1)) with active-set zero locking.
func (net *Network) RunGeneralizedKirchhoff(IExt []float64, kParam float64, polishToK2 bool, tol float64, maxIter int) ([]float64, int, time.Duration) {
	start := time.Now()
	m := len(net.Edges)
	f := net.initTopologicalFlow(IExt)

	G := make([]float64, m)
	dir := make([]float64, m)
	lockedZero := make([]bool, m)
	iters := 0
	currK := kParam

	for iter := 0; iter < maxIter; iter++ {
		iters = iter + 1
		dD := net.DelayDeriv(f)

		invExp := 1.0 / (currK - 1.0)
		for i := 0; i < m; i++ {
			if lockedZero[i] {
				G[i] = 0.0
			} else {
				G[i] = math.Max(f[i], 1e-7) / math.Pow(dD[i], invExp)
			}
		}
		U, phi, err := net.solveKirchhoff(G, IExt)
		if err != nil {
			for i := range lockedZero {
				lockedZero[i] = false
				G[i] = math.Max(f[i], 1e-7) / math.Pow(dD[i], invExp)
			}
			U, phi, _ = net.solveKirchhoff(G, IExt)
		}

		// Unlock any zero-locked edge if nodal potential gradient favors forward flow
		unlocked := false
		for i, e := range net.Edges {
			if lockedZero[i] && (U[e.From]-U[e.To]) > 1e-6 {
				lockedZero[i] = false
				G[i] = 1e-7 / math.Pow(dD[i], invExp)
				unlocked = true
			}
		}
		if unlocked {
			_, phi, _ = net.solveKirchhoff(G, IExt)
		}

		var slope float64
		for i := 0; i < m; i++ {
			dir[i] = phi[i] - f[i]
			slope += dir[i] * dD[i]
		}

		// Guarantee descent direction or switch to k = 2.0 for final KKT polish
		if slope >= 0 || (polishToK2 && math.Abs(slope)/net.DelayFunc(f) < tol*20 && currK != 2.0) {
			currK = 2.0
			for i := 0; i < m; i++ {
				if lockedZero[i] {
					G[i] = 0.0
				} else {
					G[i] = math.Max(f[i], 1e-7) / dD[i]
				}
			}
			_, phi, _ = net.solveKirchhoff(G, IExt)
			slope = 0
			for i := 0; i < m; i++ {
				dir[i] = phi[i] - f[i]
				slope += dir[i] * dD[i]
			}
		}

		if math.Abs(slope)/net.DelayFunc(f) < tol {
			break
		}

		alpha := net.lineSearchDAG(f, dir)
		for i := 0; i < m; i++ {
			f[i] += alpha * dir[i]
			if f[i] <= 1e-6 && dir[i] < -1e-9 {
				f[i] = 0.0
				lockedZero[i] = true
			}
		}
	}
	return f, iters, time.Since(start)
}
func main() {
	net := BuildBridgeDAG()
	demand := 115.0
	IExt := []float64{demand, 0.0, 0.0, 0.0, 0.0, -demand}
	tol := 1e-6
	// Warm-up run
	_, _, _ = net.RunGeneralizedKirchhoff(IExt, 2.0, false, tol, 200)
	fOSPF := net.dijkstra(net.T, 0, 5, demand)
	fFW, itFW, tFW := net.RunFrankWolfe(IExt, demand, tol, 2000)
	fK14, itK14, tK14 := net.RunGeneralizedKirchhoff(IExt, 1.4, true, tol, 200)
	fK167, itK167, tK167 := net.RunGeneralizedKirchhoff(IExt, 5.0/3.0, true, tol, 200)
	fK20, itK20, tK20 := net.RunGeneralizedKirchhoff(IExt, 2.0, false, tol, 200)
	fK30, itK30, tK30 := net.RunGeneralizedKirchhoff(IExt, 3.0, true, tol, 200)
	fmt.Printf("Generalized Kirchhoff Routing Benchmark on 6-Node Bridge DAG (Demand = %.0f)\n\n", demand)
	fmt.Printf("%-32s | %-6s | %-9s | %-13s | %-9s | %-11s\n",
		"Method / Parameter k", "Iters", "Time", "Delay D(f*)", "Max Util", "KCL Error")
	fmt.Println("---------------------------------+--------+-----------+---------------+-----------+------------")
	printRow := func(name string, iters int, dur time.Duration, f []float64) {
		dVal := net.DelayFunc(f)
		dStr := fmt.Sprintf("%.6f", dVal)
		if math.IsInf(dVal, 1) {
			dStr = "OVERLOAD!"
		}
		fmt.Printf("%-32s | %-6d | %-9v | %-13s | %5.1f%%    | %.1e\n",
			name, iters, dur.Round(time.Microsecond), dStr, net.MaxUtilization(f), net.MaxKirchhoffResidual(f, IExt))
	}
	printRow("Shortest Path (OSPF)", 1, 0, fOSPF)
	printRow("k = 1.0 (Frank-Wolfe Limit)", itFW, tFW, fFW)
	printRow("k = 1.40 -> 2.0 (Aggressive)", itK14, tK14, fK14)
	printRow("k = 1.67 -> 2.0 (Newton Scale)", itK167, tK167, fK167)
	printRow("k = 2.00 (Base Thomson/Ohm)", itK20, tK20, fK20)
	printRow("k = 3.00 -> 2.0 (Smoothed)", itK30, tK30, fK30)
	fmt.Printf("\nOptimal Link Flows (k = 1.67 -> 2.0):\n")
	for i, e := range net.Edges {
		fmt.Printf("Edge %d (%d -> %d): flow = %6.2f / %5.1f (util = %5.1f%%)\n",
			i, e.From, e.To, fK167[i], e.Capacity, (fK167[i]/e.Capacity)*100.0)
	}
}
