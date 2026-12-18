# Simulated Capture-Recapture Data with a Misclassified Variable and a Censored Outcome

An example dataset containing simulated linked data on units captured by
at least one of three sources.

## Usage

``` r
crc_example
```

## Format

A `data.frame` with 4,185 rows and the following columns:

- `source_1` – capture indicator for Source 1 (1 if the unit was
  captured, 0 otherwise),

- `source_2` – capture indicator for Source 2 (1 if the unit was
  captured, 0 otherwise),

- `source_3` – capture indicator for Source 3 (1 if the unit was
  captured, 0 otherwise),

- `group_misclass` – observed category (`"a"` or `"b"`) of a categorical
  variable subject to misclassification (see
  [crc_confusion](https://ojalab.ue.poznan.pl/misclassCRC/reference/crc_confusion.md)),

- `lower` – the lower bound of the outcome variable,

- `upper` – the upper bound of the outcome variable, either `Inf` (right
  censoring) or equal to `lower` (an exactly observed outcome).

## Details

The data-generating mechanism is as follows. We consider a population of
\\N = 5{,}000\\ units. For each unit, we assign a value of the
categorical variable `group`: `"a"` (with probability 0.4) or `"b"`
(with probability 0.6). Each unit is then assigned to Class 1 with
probability 0.8 if `group == "a"` and 0.35 if `group == "b"`, and to
Class 2 otherwise.

Let \\p_i\\ denote the probability of being captured by Source \\i\\,
\\i = 1, 2, 3\\. The capture probabilities for each class are as
follows.

|           |         |         |         |
|-----------|---------|---------|---------|
| **Class** | \\p_1\\ | \\p_2\\ | \\p_3\\ |
| 1         | 0.8     | 0.7     | 0.6     |
| 2         | 0.4     | 0.3     | 0.2     |

Given the class, capture indicators are generated independently for each
unit and each source, with the probabilities above. Once the capture
indicators have been determined, for each unit, we generate `outcome`
from the zero-truncated Poisson distribution, where the untruncated
distribution has mean 2 if `group == "a"` and 5 if `group == "b"`.

After that, we introduce `group_misclass` as the observed, potentially
misclassified, version of `group`, generated from the confusion matrix
[crc_confusion](https://ojalab.ue.poznan.pl/misclassCRC/reference/crc_confusion.md).
Moreover, each unit with `outcome >= 2` is independently right-censored
with probability 0.2, i.e., recorded as "2 or more" (`lower = 2`,
`upper = Inf`). Otherwise, we set `lower = upper = outcome`.

Finally, units not captured by any source are removed, leaving 4,185
observed units. The class, `outcome`, and the true values of `group` are
not included in `crc_example`.

The number of units in the population is 5,000, split as:

|           |           |                  |
|-----------|-----------|------------------|
| **Group** | **Class** | **No. of units** |
| `"a"`     | 1         | 1,595            |
| `"a"`     | 2         | 391              |
| `"b"`     | 1         | 1,072            |
| `"b"`     | 2         | 1,942            |

The sum of `outcome` in the population is 19,761, split as:

|           |           |                   |
|-----------|-----------|-------------------|
| **Group** | **Class** | **Outcome total** |
| `"a"`     | 1         | 3,690             |
| `"a"`     | 2         | 909               |
| `"b"`     | 1         | 5,419             |
| `"b"`     | 2         | 9,743             |

## Examples

``` r
head(crc_example)
#>   source_1 source_2 source_3 group_misclass lower upper
#> 1        1        1        0              a     1     1
#> 2        1        1        0              a     1     1
#> 3        0        1        0              a     2     2
#> 4        1        1        0              a     3     3
#> 5        1        1        1              a     1     1
#> 6        1        1        1              b     2   Inf
```
