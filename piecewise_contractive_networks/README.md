# Part II — Piecewise contractive networks

Computational material for Part II of the thesis. A piecewise contractive
network (PCN) on the cube $X=[0,1]^N$ is the map
$F_{a,B}(x)=ax+(1-a)B(Q_\theta(x))$, where $Q_\theta$ records the threshold
decisions, $B$ is a Boolean update and $0\le a<1$ is the contraction
parameter (Definition 5.1.2). Part II studies which conclusions of the
Boolean theory of Part I survive this continuous memory, and what replaces
them when the decision histories branch.

| Chapter | Topic | Computational material |
|---|---|---|
| 5 | Piecewise contractive networks: lift of Boolean dynamics | [`chapters_05_06_exact_symbolic_dynamics/`](chapters_05_06_exact_symbolic_dynamics/) |
| 6 | Complexity and asymptotic behaviour | [`chapters_05_06_exact_symbolic_dynamics/`](chapters_05_06_exact_symbolic_dynamics/) (Figure 6.1 is built in the next folder) |
| 7 | Numerical experiments | [`chapters_07_08_numerics_and_mean_field/`](chapters_07_08_numerics_and_mean_field/) |
| 8 | Mean-field approximations | [`chapters_07_08_numerics_and_mean_field/`](chapters_07_08_numerics_and_mean_field/) |

Chapters 5 and 6 are theoretical; their worked examples are verified in
exact rational arithmetic. Chapters 7 and 8 share one archive of 80
simulation summaries and 480 mean-field predictions, so their scripts live
in a single folder.

## Running everything in Part II

```sh
pip install -r ../requirements.txt
make -C chapters_05_06_exact_symbolic_dynamics          # < 1 s, standard library only
make -C chapters_07_08_numerics_and_mean_field          # ~ 30 s
```

## What can and cannot be reproduced

The network simulations that produced the 80 archived summaries were run
before this repository existed. Their seeds, graph instances and trajectory
records were not preserved, so the summaries are distributed as archived
data and are **not** regenerated here. Everything computed from them is
regenerated and checked: the 480 mean-field predictions (by rerunning the
original program), the four tables and the ten figures of Chapters 6–8.
The Julia program in `source/` documents the simulation and counting
procedure (Definitions 7.1.1–7.1.2); it is an example, not a run manifest.
