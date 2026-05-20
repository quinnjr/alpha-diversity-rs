# alpha-diversity-rs

Rust replacements for the **Shannon**, **Simpson** and **Chao1** PluMA plugins.

A single monolithic crate, building one `libalpha_diversity.so`, that exports
three sets of [`pluma-plugin-trait`](https://crates.io/crates/pluma-plugin-trait)
FFI entry points (`Shannon_plugin_*`, `Simpson_plugin_*`, `Chao1_plugin_*`).
PluMA's Rust loader uses the directory-name prefix when resolving symbols, so
one `.so` symlinked under three plugin directories serves all three plugins:

```
PluMA/plugins/Shannon/libShannonPlugin.so  -> ../../../alpha-diversity-rs/target/release/libalpha_diversity.so
PluMA/plugins/Simpson/libSimpsonPlugin.so  -> ../../../alpha-diversity-rs/target/release/libalpha_diversity.so
PluMA/plugins/Chao1/libChao1Plugin.so      -> ../../../alpha-diversity-rs/target/release/libalpha_diversity.so
```

## Indices

| Plugin | Formula | Matches |
|---|---|---|
| Shannon | `H' = -Σ p_i · ln(p_i)` | `vegan::diversity(index = "shannon")`, phyloseq `estimate_richness("Shannon")` |
| Simpson | Gini–Simpson `1 - Σ p_i²` | `vegan::diversity(index = "simpson")`, phyloseq `estimate_richness("Simpson")` |
| Chao1 | bias-corrected `S_obs + F1·(F1−1)/(2·(F2+1))` | phyloseq `estimate_richness("Chao1")` |

For real-valued (e.g. rarefied or scaled) tables, Chao1 detects singletons /
doubletons on rounded integer counts.

## Parameter file

Whitespace-delimited (`#` comments ignored). Same shape used by the
upstream R plugins:

```
otufile    CSV/otu_table_normalized.csv
mapping    sample_data.csv         # optional
column     Description             # optional, column in the metadata file
```

`otufile` is an OTU table with taxa as rows and samples as columns (header =
sample IDs, first column = OTU IDs). The optional `mapping`+`column` pair adds
a per-sample group label to the output for downstream plotting.

## Output

PluMA passes `output()` an *output prefix*. The plugin writes:

- `<prefix>.csv` — `sample,<Metric>[,group]` rows.
- `<prefix>.json` — matplotlib/plotly-ready payload:

  ```json
  {
    "metric": "Shannon",
    "samples": ["PD_001", "PD_002", "..."],
    "values":  [2.1934, 1.8821, ...],
    "groups":  ["Case", "Case", ...],
    "group_column": "Description"
  }
  ```

  Consumed by the `LLMSummarizer` plugin or any matplotlib/plotly renderer
  to reproduce an equivalent `plot_richness` figure.

## Building

```bash
cargo build --release
```

Output: `target/release/libalpha_diversity.so`.

## Installing into a PluMA tree

```bash
cd /path/to/PluMA/plugins
for name in Shannon Simpson Chao1; do
  mkdir -p "$name"
  ln -sfn ../../../alpha-diversity-rs/target/release/libalpha_diversity.so \
          "$name/lib${name}Plugin.so"
  # The Rust loader globs <plugin>/Cargo.toml, so also stub one:
  [ -f "$name/Cargo.toml" ] || ln -sfn ../../../alpha-diversity-rs/Cargo.toml \
          "$name/Cargo.toml"
done
```

## Tests

```bash
cargo test
```

## Benchmarks

```bash
cargo bench
```

Criterion benches the per-sample reductions across 50×500, 200×2000, and
1000×5000 OTU tables.

## License

MIT
