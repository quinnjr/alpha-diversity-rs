//! Alpha-diversity plugins for PluMA.
//!
//! One cdylib, three plugin entry points: **Shannon**, **Simpson**
//! (Gini–Simpson `1 - D`) and **Chao1** (bias-corrected richness).
//!
//! All three share the same I/O contract (phyloseq's `read_csv2phyloseq`
//! OTU-table shape: taxa as rows, samples as columns, with first column = OTU
//! IDs and header = sample IDs) and the same optional sample-metadata
//! grouping. They differ only in the per-sample reduction.
//!
//! ## Loading from PluMA
//!
//! A single `libalpha_diversity.so` is built and dropped under three plugin
//! directories so PluMA's loader can find the right prefixed FFI exports:
//!
//! ```text
//! PluMA/plugins/Shannon/libShannonPlugin.so  -> ../../../alpha-diversity-rs/target/release/libalpha_diversity.so
//! PluMA/plugins/Simpson/libSimpsonPlugin.so  -> ../../../alpha-diversity-rs/target/release/libalpha_diversity.so
//! PluMA/plugins/Chao1/libChao1Plugin.so      -> ../../../alpha-diversity-rs/target/release/libalpha_diversity.so
//! ```
//!
//! PluMA's `Rust::loadRustPlugin` looks up `<PluginName>_plugin_create`
//! (etc.) first and only falls back to the unprefixed names. Because this
//! crate exports `Shannon_plugin_create`, `Simpson_plugin_create` and
//! `Chao1_plugin_create` from the same `.so`, the three symlinked plugin
//! directories all resolve to the right vtable.

use pluma_plugin_trait::PluMAPlugin;
use rayon::prelude::*;
use serde::Serialize;
use std::collections::HashMap;
use std::error::Error;
use std::ffi::CStr;
use std::os::raw::c_char;
use std::path::{Path, PathBuf};

/// Which alpha-diversity index a plugin computes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DiversityMetric {
    Shannon,
    Simpson,
    Chao1,
}

impl DiversityMetric {
    pub fn name(&self) -> &'static str {
        match self {
            DiversityMetric::Shannon => "Shannon",
            DiversityMetric::Simpson => "Simpson",
            DiversityMetric::Chao1 => "Chao1",
        }
    }

    #[inline]
    fn reduce(&self, counts: &[f64]) -> f64 {
        match self {
            DiversityMetric::Shannon => shannon(counts),
            DiversityMetric::Simpson => simpson(counts),
            DiversityMetric::Chao1 => chao1(counts),
        }
    }
}

// ---------------------------------------------------------------------------
// Pure metrics
// ---------------------------------------------------------------------------

/// Shannon's diversity index, `H' = -Σ p_i ln(p_i)`, with natural log
/// (matching phyloseq/`vegan::diversity(index = "shannon")`).
#[inline]
pub fn shannon(counts: &[f64]) -> f64 {
    let total: f64 = counts.iter().sum();
    if total <= 0.0 {
        return 0.0;
    }
    let mut h = 0.0;
    for &c in counts {
        if c > 0.0 {
            let p = c / total;
            h -= p * p.ln();
        }
    }
    h
}

/// Gini–Simpson diversity index, `1 - Σ p_i^2`. Matches phyloseq's
/// `estimate_richness(measures = "Simpson")` and
/// `vegan::diversity(index = "simpson")`.
#[inline]
pub fn simpson(counts: &[f64]) -> f64 {
    let total: f64 = counts.iter().sum();
    if total <= 0.0 {
        return 0.0;
    }
    let mut d = 0.0;
    for &c in counts {
        if c > 0.0 {
            let p = c / total;
            d += p * p;
        }
    }
    1.0 - d
}

/// Bias-corrected Chao1 richness estimator,
/// `S_obs + F1·(F1−1) / (2·(F2+1))`. For non-integer counts, singletons and
/// doubletons are detected on the rounded values.
#[inline]
pub fn chao1(counts: &[f64]) -> f64 {
    let mut s_obs = 0.0;
    let mut f1 = 0.0;
    let mut f2 = 0.0;
    for &c in counts {
        if c > 0.0 {
            s_obs += 1.0;
        }
        let rounded = c.round();
        if (rounded - 1.0).abs() < f64::EPSILON {
            f1 += 1.0;
        } else if (rounded - 2.0).abs() < f64::EPSILON {
            f2 += 1.0;
        }
    }
    s_obs + (f1 * (f1 - 1.0)) / (2.0 * (f2 + 1.0))
}

// ---------------------------------------------------------------------------
// Parameter / table I/O
// ---------------------------------------------------------------------------

/// Resolve a path referenced *inside* a parameter file against the PluMA
/// pipeline convention.
///
/// PluMA pipelines lay out parameter files at `<prefix>/parameters/<name>.txt`
/// and treat all paths inside those files as relative to `<prefix>` (this is
/// what the upstream R plugins do via `paste(prefix(), ...)`). We don't have
/// access to PluMA's runtime prefix, so we infer it from the parameter
/// file's grandparent directory. Fallbacks: the parameter file's parent
/// directory, then the raw value.
pub fn resolve_input_path(param_file: &Path, value: &str) -> PathBuf {
    let p = Path::new(value);
    if p.is_absolute() {
        return p.to_path_buf();
    }
    let param_dir = param_file.parent();
    let prefix = param_dir.and_then(Path::parent);
    if let Some(pre) = prefix {
        let candidate = pre.join(p);
        if candidate.exists() {
            return candidate;
        }
    }
    if let Some(pd) = param_dir {
        let candidate = pd.join(p);
        if candidate.exists() {
            return candidate;
        }
    }
    prefix
        .map(|pre| pre.join(p))
        .unwrap_or_else(|| p.to_path_buf())
}

fn read_parameters<P: AsRef<Path>>(path: P) -> Result<HashMap<String, String>, Box<dyn Error>> {
    let text = std::fs::read_to_string(path)?;
    let mut params = HashMap::new();
    for raw in text.lines() {
        let line = raw.split('#').next().map(|s| s.trim()).unwrap_or("");
        if line.is_empty() {
            continue;
        }
        let mut it = line.split_whitespace();
        if let (Some(k), Some(v)) = (it.next(), it.next()) {
            params.insert(k.to_string(), v.to_string());
        }
    }
    Ok(params)
}

pub(crate) fn read_otu_csv<P: AsRef<Path>>(
    path: P,
) -> Result<(Vec<String>, Vec<String>, Vec<Vec<f64>>), Box<dyn Error>> {
    let mut reader = csv::ReaderBuilder::new()
        .has_headers(true)
        .flexible(true)
        .from_path(path)?;

    let headers = reader.headers()?.clone();
    let samples: Vec<String> = headers.iter().skip(1).map(|s| s.to_string()).collect();
    let num_samples = samples.len();
    let mut otus: Vec<String> = Vec::new();
    let mut counts: Vec<Vec<f64>> = vec![Vec::new(); num_samples];

    for record in reader.records() {
        let record = record?;
        let mut it = record.iter();
        if let Some(otu) = it.next() {
            otus.push(otu.to_string());
            for (i, field) in it.enumerate() {
                if i < num_samples {
                    counts[i].push(field.trim().parse::<f64>().unwrap_or(0.0));
                }
            }
        }
    }

    Ok((samples, otus, counts))
}

pub(crate) fn read_metadata_column<P: AsRef<Path>>(
    path: P,
    column: &str,
) -> Result<HashMap<String, String>, Box<dyn Error>> {
    let mut reader = csv::ReaderBuilder::new()
        .has_headers(true)
        .flexible(true)
        .from_path(path)?;

    let headers = reader.headers()?.clone();
    let col_idx = match headers.iter().position(|h| h == column) {
        Some(i) => i,
        None => return Ok(HashMap::new()),
    };

    let mut out = HashMap::new();
    for record in reader.records() {
        let record = record?;
        if let Some(sample_id) = record.get(0) {
            if let Some(val) = record.get(col_idx) {
                out.insert(sample_id.to_string(), val.to_string());
            }
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Plugin state shared across the three metrics
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Serialize)]
pub struct SampleDiversity {
    pub sample: String,
    pub value: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub struct DiversityPlotData {
    pub metric: &'static str,
    pub samples: Vec<String>,
    pub values: Vec<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub groups: Option<Vec<String>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub group_column: Option<String>,
}

#[derive(Debug, Clone)]
pub struct AlphaDiversityPlugin {
    metric: DiversityMetric,
    samples: Vec<String>,
    otus: Vec<String>,
    counts: Vec<Vec<f64>>, // counts[sample][otu]
    mapping_path: Option<String>,
    group_column: Option<String>,
    results: Vec<SampleDiversity>,
}

impl AlphaDiversityPlugin {
    pub fn new(metric: DiversityMetric) -> Self {
        Self {
            metric,
            samples: Vec::new(),
            otus: Vec::new(),
            counts: Vec::new(),
            mapping_path: None,
            group_column: None,
            results: Vec::new(),
        }
    }

    pub fn from_matrix(
        metric: DiversityMetric,
        samples: Vec<String>,
        otus: Vec<String>,
        counts: Vec<Vec<f64>>,
    ) -> Self {
        Self {
            metric,
            samples,
            otus,
            counts,
            mapping_path: None,
            group_column: None,
            results: Vec::new(),
        }
    }

    pub fn metric(&self) -> DiversityMetric {
        self.metric
    }

    pub fn results(&self) -> &[SampleDiversity] {
        &self.results
    }

    pub fn num_samples(&self) -> usize {
        self.samples.len()
    }

    pub fn num_otus(&self) -> usize {
        self.otus.len()
    }

    fn resolve_groups(&self) -> Option<HashMap<String, String>> {
        let path = self.mapping_path.as_ref()?;
        let col = self.group_column.as_ref()?;
        read_metadata_column(path, col).ok()
    }

    fn write_csv<P: AsRef<Path>>(&self, path: P) -> Result<(), Box<dyn Error>> {
        let mut writer = csv::Writer::from_path(path)?;
        let metric = self.metric.name();
        let with_group = self.results.iter().any(|r| r.group.is_some());
        let header: Vec<&str> = if with_group {
            vec!["sample", metric, "group"]
        } else {
            vec!["sample", metric]
        };
        writer.write_record(&header)?;
        for r in &self.results {
            if with_group {
                writer.write_record(&[
                    r.sample.as_str(),
                    &format!("{:.6}", r.value),
                    r.group.as_deref().unwrap_or(""),
                ])?;
            } else {
                writer.write_record(&[r.sample.as_str(), &format!("{:.6}", r.value)])?;
            }
        }
        writer.flush()?;
        Ok(())
    }

    fn write_json<P: AsRef<Path>>(&self, path: P) -> Result<(), Box<dyn Error>> {
        let groups: Option<Vec<String>> = if self.results.iter().any(|r| r.group.is_some()) {
            Some(
                self.results
                    .iter()
                    .map(|r| r.group.clone().unwrap_or_default())
                    .collect(),
            )
        } else {
            None
        };
        let payload = DiversityPlotData {
            metric: self.metric.name(),
            samples: self.results.iter().map(|r| r.sample.clone()).collect(),
            values: self.results.iter().map(|r| r.value).collect(),
            groups,
            group_column: self.group_column.clone(),
        };
        let json = serde_json::to_string_pretty(&payload)?;
        std::fs::write(path, json)?;
        Ok(())
    }
}

impl PluMAPlugin for AlphaDiversityPlugin {
    fn input(&mut self, filepath: String) -> Result<(), Box<dyn Error>> {
        let param_file = PathBuf::from(&filepath);
        let params = read_parameters(&param_file)?;
        let otu_raw = params
            .get("otufile")
            .ok_or("parameter file missing 'otufile'")?;
        let otu_path = resolve_input_path(&param_file, otu_raw);
        let (samples, otus, counts) = read_otu_csv(&otu_path)?;
        self.samples = samples;
        self.otus = otus;
        self.counts = counts;
        self.mapping_path = params
            .get("mapping")
            .map(|v| resolve_input_path(&param_file, v).to_string_lossy().into_owned());
        self.group_column = params.get("column").cloned();
        Ok(())
    }

    fn run(&mut self) -> Result<(), Box<dyn Error>> {
        let groups = self.resolve_groups();
        let metric = self.metric;
        let values: Vec<f64> = if self.samples.len() >= 32 {
            self.counts.par_iter().map(|c| metric.reduce(c)).collect()
        } else {
            self.counts.iter().map(|c| metric.reduce(c)).collect()
        };
        self.results = self
            .samples
            .iter()
            .zip(values.iter())
            .map(|(s, &v)| SampleDiversity {
                sample: s.clone(),
                value: v,
                group: groups.as_ref().and_then(|g| g.get(s).cloned()),
            })
            .collect();
        Ok(())
    }

    fn output(&mut self, filepath: String) -> Result<(), Box<dyn Error>> {
        // The PluMA convention is that `filepath` is an output prefix; the
        // existing diversity plugins emit `<prefix>.csv` and `<prefix>.pdf`.
        // We emit `<prefix>.csv` plus a `<prefix>.json` payload for the
        // matplotlib-style renderer.
        let csv_path = format!("{filepath}.csv");
        let json_path = format!("{filepath}.json");
        self.write_csv(csv_path)?;
        self.write_json(json_path)?;
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// FFI exports — three sets, one per plugin name
// ---------------------------------------------------------------------------

macro_rules! plugin_ffi {
    ($metric:expr, $create:ident, $destroy:ident, $input:ident, $run:ident, $output:ident) => {
        #[unsafe(no_mangle)]
        pub extern "C" fn $create() -> *mut std::ffi::c_void {
            let plugin = Box::new(AlphaDiversityPlugin::new($metric));
            Box::into_raw(plugin) as *mut std::ffi::c_void
        }

        #[unsafe(no_mangle)]
        pub extern "C" fn $destroy(ptr: *mut std::ffi::c_void) {
            if !ptr.is_null() {
                unsafe {
                    let _ = Box::from_raw(ptr as *mut AlphaDiversityPlugin);
                }
            }
        }

        #[unsafe(no_mangle)]
        pub extern "C" fn $input(ptr: *mut std::ffi::c_void, filename: *const c_char) {
            if ptr.is_null() || filename.is_null() {
                return;
            }
            unsafe {
                let plugin = &mut *(ptr as *mut AlphaDiversityPlugin);
                let s = CStr::from_ptr(filename).to_str().unwrap_or("").to_string();
                if let Err(e) = plugin.input(s) {
                    eprintln!("[{}] input error: {}", $metric.name(), e);
                }
            }
        }

        #[unsafe(no_mangle)]
        pub extern "C" fn $run(ptr: *mut std::ffi::c_void) {
            if ptr.is_null() {
                return;
            }
            unsafe {
                let plugin = &mut *(ptr as *mut AlphaDiversityPlugin);
                if let Err(e) = plugin.run() {
                    eprintln!("[{}] run error: {}", $metric.name(), e);
                }
            }
        }

        #[unsafe(no_mangle)]
        pub extern "C" fn $output(ptr: *mut std::ffi::c_void, filename: *const c_char) {
            if ptr.is_null() || filename.is_null() {
                return;
            }
            unsafe {
                let plugin = &mut *(ptr as *mut AlphaDiversityPlugin);
                let s = CStr::from_ptr(filename).to_str().unwrap_or("").to_string();
                if let Err(e) = plugin.output(s) {
                    eprintln!("[{}] output error: {}", $metric.name(), e);
                }
            }
        }
    };
}

plugin_ffi!(
    DiversityMetric::Shannon,
    Shannon_plugin_create,
    Shannon_plugin_destroy,
    Shannon_plugin_input,
    Shannon_plugin_run,
    Shannon_plugin_output
);

plugin_ffi!(
    DiversityMetric::Simpson,
    Simpson_plugin_create,
    Simpson_plugin_destroy,
    Simpson_plugin_input,
    Simpson_plugin_run,
    Simpson_plugin_output
);

plugin_ffi!(
    DiversityMetric::Chao1,
    Chao1_plugin_create,
    Chao1_plugin_destroy,
    Chao1_plugin_input,
    Chao1_plugin_run,
    Chao1_plugin_output
);

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

    fn write_tmp(content: &str) -> NamedTempFile {
        let mut f = NamedTempFile::new().unwrap();
        write!(f, "{}", content).unwrap();
        f
    }

    #[test]
    fn shannon_uniform_distribution_matches_log_n() {
        assert!((shannon(&[25.0, 25.0, 25.0, 25.0]) - (4.0_f64).ln()).abs() < 1e-9);
    }

    #[test]
    fn shannon_single_species_is_zero() {
        assert!((shannon(&[10.0, 0.0, 0.0])).abs() < 1e-12);
    }

    #[test]
    fn simpson_uniform_distribution_matches_one_minus_inv_n() {
        // Four equal species: 1 - 4·(1/4)^2 = 0.75
        assert!((simpson(&[1.0, 1.0, 1.0, 1.0]) - 0.75).abs() < 1e-12);
    }

    #[test]
    fn simpson_dominated_community_is_low() {
        assert!(simpson(&[1000.0, 1.0]) < 0.01);
    }

    #[test]
    fn chao1_no_singletons_equals_observed_richness() {
        assert!((chao1(&[5.0, 7.0, 9.0]) - 3.0).abs() < 1e-9);
    }

    #[test]
    fn chao1_singleton_correction() {
        // F1=1, F2=0 → 2 + 0 = 2
        assert!((chao1(&[1.0, 5.0]) - 2.0).abs() < 1e-9);
        // F1=2, F2=1 → 3 + 2·1/(2·2) = 3.5
        assert!((chao1(&[1.0, 1.0, 2.0]) - 3.5).abs() < 1e-9);
    }

    #[test]
    fn plugin_lifecycle_works_for_shannon() {
        let csv = "OTU,SampleA,SampleB,SampleC\nsp1,10,1,0\nsp2,10,2,0\nsp3,10,3,5\nsp4,10,4,5\n";
        let otu_file = write_tmp(csv);
        let params = format!("otufile {}\n", otu_file.path().display());
        let pf = write_tmp(&params);

        let mut plugin = AlphaDiversityPlugin::new(DiversityMetric::Shannon);
        plugin.input(pf.path().to_string_lossy().into_owned()).unwrap();
        plugin.run().unwrap();
        assert_eq!(plugin.num_samples(), 3);
        assert_eq!(plugin.num_otus(), 4);
        // SampleA is uniform across 4 species → ln 4
        assert!((plugin.results()[0].value - (4.0_f64).ln()).abs() < 1e-9);
    }

    #[test]
    fn ffi_create_and_destroy_round_trip() {
        let ptr = Shannon_plugin_create();
        assert!(!ptr.is_null());
        Shannon_plugin_destroy(ptr);
        let ptr2 = Simpson_plugin_create();
        assert!(!ptr2.is_null());
        Simpson_plugin_destroy(ptr2);
        let ptr3 = Chao1_plugin_create();
        assert!(!ptr3.is_null());
        Chao1_plugin_destroy(ptr3);
    }

    #[test]
    fn resolve_input_path_uses_pluma_prefix_convention() {
        // <prefix>/parameters/foo.txt with value "CSV/x.csv"
        //   -> <prefix>/CSV/x.csv
        let tmp = tempfile::tempdir().unwrap();
        let prefix = tmp.path();
        let params_dir = prefix.join("parameters");
        let csv_dir = prefix.join("CSV");
        std::fs::create_dir_all(&params_dir).unwrap();
        std::fs::create_dir_all(&csv_dir).unwrap();
        let target = csv_dir.join("x.csv");
        std::fs::write(&target, "OTU\n").unwrap();
        let param_file = params_dir.join("foo.txt");
        std::fs::write(&param_file, "otufile CSV/x.csv\n").unwrap();

        let resolved = resolve_input_path(&param_file, "CSV/x.csv");
        assert_eq!(resolved, target);
    }

    #[test]
    fn resolve_input_path_falls_back_to_param_dir() {
        // If <prefix>/value doesn't exist but <param_dir>/value does, use that.
        let tmp = tempfile::tempdir().unwrap();
        let params_dir = tmp.path().join("parameters");
        std::fs::create_dir_all(&params_dir).unwrap();
        let target = params_dir.join("x.csv");
        std::fs::write(&target, "OTU\n").unwrap();
        let param_file = params_dir.join("foo.txt");
        std::fs::write(&param_file, "").unwrap();

        let resolved = resolve_input_path(&param_file, "x.csv");
        assert_eq!(resolved, target);
    }

    #[test]
    fn resolve_input_path_preserves_absolute() {
        let p = resolve_input_path(Path::new("/etc/foo.txt"), "/absolute/path.csv");
        assert_eq!(p, PathBuf::from("/absolute/path.csv"));
    }

    #[test]
    fn group_labels_attach_when_mapping_present() {
        let otu_csv = "OTU,Pat1,Pat2\nsp1,1,2\nsp2,3,4\n";
        let otu_file = write_tmp(otu_csv);
        let map_csv = "sample,Description\nPat1,Case\nPat2,Control\n";
        let map_file = write_tmp(map_csv);

        let params = format!(
            "otufile {}\nmapping {}\ncolumn Description\n",
            otu_file.path().display(),
            map_file.path().display()
        );
        let pf = write_tmp(&params);

        let mut plugin = AlphaDiversityPlugin::new(DiversityMetric::Simpson);
        plugin.input(pf.path().to_string_lossy().into_owned()).unwrap();
        plugin.run().unwrap();

        assert_eq!(plugin.results()[0].group.as_deref(), Some("Case"));
        assert_eq!(plugin.results()[1].group.as_deref(), Some("Control"));
    }
}
