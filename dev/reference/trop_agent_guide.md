# Read the offline agent guide

Read the offline agent guide

## Usage

``` r
trop_agent_guide(skill = FALSE)
```

## Arguments

- skill:

  If true, read the reusable SKILL.md instead of the guide.

## Value

A single string of Markdown, including a runnable example in the default
guide. No files are installed into an agent configuration.

## Examples

``` r
guide <- trop_agent_guide()
cat(substr(guide, 1, 70))
#> # Using fasttrop 0.7 in R
#> 
#> The package runs locally with no service ac
```
