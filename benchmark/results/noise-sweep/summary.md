# Planner comparison

Local simulation. Lower error is better.

| Method | Allocation | Required cases complete | Qualifying macro RMSE |
| --- | --- | ---: | ---: |
| starter | coefficient | 16/16 | 0.028786 |
| workbook_average | coefficient | 16/16 | 0.030063 |
| calibrated_mean | coefficient | 16/16 | 0.031254 |
| edge | coefficient | 16/16 | 0.031254 |

Mean squared error across targets, then repetitions, then cases within family/feasibility strata; equal mean over required strata; square root.

Every required case must have all repetitions and targets. Otherwise macro_rmse is null; conditional errors are not a qualifying score.

Conditional error in scores.json uses completed required cases only and is not comparable across different coverage.
