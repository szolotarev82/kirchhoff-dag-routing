[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24958437.svg)](https://doi.org/10.5281/zenodo.24958437)
# Kirchhoff-DAG-Routing: Generalized Energetic Traffic Assignment ($k \ge 1$)

A fast Go implementation and benchmark of a **generalized energetic routing algorithm** for arbitrary **Directed Acyclic Graphs (DAGs)** with directional cross-edges (Wheatstone-style bridges).

By introducing a single structural power exponent $k \in [1, +\infty)$, this framework unifies classical combinatorial shortest-path routing ($k = 1$, Frank–Wolfe / Dijkstra) and non-linear electrical circuit solvers ($k > 1$) into one continuous mathematical scale—achieving up to **38x speedup** over Frank–Wolfe while maintaining machine-precision flow conservation ($10^{-14}$).

## Mathematical Foundation

### 1. Problem Formulation

Given a DAG $\mathcal{G} = (\mathcal{V}, \mathcal{E})$ with node-arc incidence matrix $A$, external demand vector $I_{\text{ext}}$, link capacities $C_i$, and free-flow latencies $t_i$, we minimize the total network delay:

$$\min_{f} \; D(f) = \sum_{i=1}^{M} \left( t_i f_i + \beta \frac{f_i}{C_i - f_i} \right)$$

subject to Kirchhoff's Current Law (flow conservation) and capacity bounds:

$$A f = I_{\text{ext}}, \qquad 0 \le f_i < C_i, \quad i = 1, \dots, M$$

### 2. Kron's Tensor Transformation & Generalized Ohm's Law

Following **Gabriel Kron's tensor network analysis**, an arbitrary DAG can be mapped into a basis of parallel path flows $\tilde{f}$ ($f = C\tilde{f}$), keeping the generalized $k$-th order dissipated power invariant ($P_k(\varphi) = \tilde{P}_k(\tilde{\varphi}) = \text{inv}$):

$$P_k(\varphi) = \sum_{i=1}^{M} \varphi_i^k \cdot \left( \frac{1}{f_i^{k-1}} \frac{\partial D}{\partial f_i} \right) \longrightarrow \min$$

Equating voltage drops across parallel paths ($\partial P_k / \partial \tilde{\varphi}_p = \partial P_k / \partial \tilde{\varphi}_q$) and taking the $(k - 1)$-th root yields a linearized Ohm's law $U = \varphi R$ with equivalent branch conductances:

$$R_i = \frac{1}{f_i} \left( \frac{\partial D}{\partial f_i} \right)^{\frac{1}{k-1}}, \qquad G_i = \frac{1}{R_i} = \frac{f_i}{\left( \frac{\partial D}{\partial f_i} \right)^{\frac{1}{k-1}}}$$

At each iteration, auxiliary currents $\varphi$ are obtained by solving the linear nodal potential system, followed by a relaxation step with active-set zero-locking for directional cross-edges:

$$\big(A \cdot \mathrm{diag}(G) \cdot A^T\big) U = I_{\text{ext}}, \qquad f^{(n+1)} = f^{(n)} + \alpha \big(\varphi - f^{(n)}\big)$$

### 3. Unified Algorithm Scale by Parameter $k$

* **$k = 1$ (Frank–Wolfe Limit):** $P_1(\varphi) = \sum \varphi_i (\partial D / \partial f_i)$ reduces directly to the classical all-or-nothing shortest-path subproblem (Dijkstra / Bellman–Ford), suffering from zigzagging near the optimum.
* **$k \in (1, 2)$ (Curvature-Matched Acceleration):** For M/M/1 hyperbolic queueing delays, setting $k_{\text{opt}} = 5/3 \approx 1.67$ matches the third-order decay rate of Newton's method without computing second derivatives (Hessians).
* **$k = 2$ (Base Thomson / Kirchhoff Solver):** Standard quadratic power dissipation where conductance simplifies to linear ratio $G_i = f_i / D'_i$, guaranteeing exact KKT stationarity and monotonic descent.
* **$k > 2$ (Smoothed Regime):** High-order root extraction dampens derivative spikes on noisy cost functions.

## Benchmark Topology (`BuildBridgeDAG`)

A 6-node DAG with two parallel corridors and two directional cross-edges (`R1 -> R3` and `R2 -> R4`), tested under a total demand of `115 Gbps`:

```mermaid
flowchart LR
    classDef src fill:#e8f5e9,stroke:#2e7d32,stroke-width:2px,color:#1b5e20,font-weight:bold;
    classDef router fill:#e1f5fe,stroke:#0277bd,stroke-width:2px,color:#01579b,font-weight:bold;
    classDef sink fill:#eceff1,stroke:#455a64,stroke-width:2px,color:#263238,font-weight:bold;

    S((S<br/>+115G)):::src
    T((T<br/>-115G)):::sink

    subgraph Upper ["Upper Corridor"]
        direction LR
        R1((R1)):::router -->|"70G / 6ms"| R2((R2)):::router
    end

    subgraph Lower ["Lower Corridor"]
        direction LR
        R3((R3)):::router -->|"130G / 4ms"| R4((R4)):::router
    end

    %% Entry & Exit Links
    S -->|"130G / 3ms"| R1
    S -->|"130G / 12ms"| R3
    R2 -->|"120G / 4ms"| T
    R4 -->|"100G / 4ms"| T

    %% Directional Cross-Edges (Bridges)
    R1 -.->|"80G / 2ms"| R3
    R2 -.->|"65G / 2ms"| R4

    linkStyle 0,1,2,3,4 stroke:#546e7a,stroke-width:2px;
    linkStyle 5 stroke:#d32f2f,stroke-width:2.5px;
    linkStyle 6,7 stroke:#0288d1,stroke-width:2px,stroke-dasharray: 5 5;
```

* **Solid grey arrows:** primary corridor links (`Capacity / Free-flow latency`).
* **Solid red arrow (`R4 -> T`):** exit bottleneck (`100 Gbps` capacity).
* **Dashed blue arrows (`R1 -> R3`, `R2 -> R4`):** directional cross-edges (bridges) connecting the upper and lower corridors.

## Benchmark Results

Stopping tolerance: `1e-6` | Total Demand: `115 Gbps`

| Method / Parameter $k$ | Iterations | Execution Time | Total Delay $D(f^*)$ | Max Link Util | KCL Residual |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Shortest Path (OSPF)** | `1` | `< 1 µs` | **`OVERLOAD!`** | **`164.3%`** | `0.0e+00` |
| **$k = 1.0$ (Frank–Wolfe Limit)** | `2000` *(cap)* | `4.064 ms` | `1670.025351` | `87.7%` | `2.6e-13` |
| **$k = 1.40 \to 2.0$ (Aggressive)** | `32` | `132 µs` | `1669.746064` | `87.5%` | `2.8e-14` |
| **$k = 1.67 \to 2.0$ (Newton Scale)** | **`26`** | **`106 µs`** | **`1669.745769`** | **`87.5%`** | **`5.7e-14`** |
| **$k = 2.00$ (Base Thomson/Ohm)** | `35` | `125 µs` | `1669.745247` | `87.5%` | `7.1e-14` |
| **$k = 3.00 \to 2.0$ (Smoothed)** | `112` | `424 µs` | `1669.746302` | `87.5%` | `5.7e-14` |

## Quick Start

```bash
git clone https://github.com/szolotarev82/kirchhoff-dag-routing.git
cd kirchhoff-dag-routing
go mod tidy
go run main.go
```

## References

1. G. Kron, *"Tensor Analysis of Networks"*, John Wiley & Sons, 1939.
2. S. V. Zolotarev, *"Statistical Analysis of Information Systems by the Tensor Method in the Presence of Random Distortions"*, PhD Thesis (01.04.03 — Radiophysics), Voronezh State University, 2008, Chapter 2.
