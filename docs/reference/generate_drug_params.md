# Generate the drug parameters

Draw the Hill coefficient, EC50 and E inf of every drug in every cell
line at once, so that they can be shared by all the parts of one
synthetic screen.

## Usage

``` r
generate_drug_params(drugs, cell_lines)
```

## Arguments

- drugs:

  data.table with drugs

- cell_lines:

  data.table with cell lines

## Value

list with the matrices `hill_coef`, `ec50` and `e_inf` (drugs in rows,
cell lines in columns)

## Examples

``` r
params <- generate_drug_params(create_synthetic_drugs(), create_synthetic_cell_lines())
names(params)
#> [1] "hill_coef" "ec50"      "e_inf"    
```
