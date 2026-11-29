# Planner comparison

Local simulation. Lower error is better.

| Method | Allocation | Required cases complete | Qualifying macro RMSE |
| --- | --- | ---: | ---: |
| direct | coefficient | 6/10 | Unavailable |
| auto_cut | coefficient | 10/10 | 0.027643 |
| starter | coefficient | 10/10 | 0.027643 |
| proxy_policy | coefficient | 9/10 | Unavailable |

Mean squared error across targets, then repetitions, then cases within family/feasibility strata; equal mean over required strata; square root.

Every required case must have all repetitions and targets. Otherwise macro_rmse is null; conditional errors are not a qualifying score.

Conditional error in scores.json uses completed required cases only and is not comparable across different coverage.
