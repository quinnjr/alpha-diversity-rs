use alpha_diversity::{AlphaDiversityPlugin, DiversityMetric};
use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};
use pluma_plugin_trait::PluMAPlugin;
use std::hint::black_box;

fn generate_matrix(num_samples: usize, num_otus: usize) -> (Vec<String>, Vec<String>, Vec<Vec<f64>>) {
    let samples: Vec<String> = (0..num_samples).map(|i| format!("S{i}")).collect();
    let otus: Vec<String> = (0..num_otus).map(|j| format!("OTU{j}")).collect();
    let counts: Vec<Vec<f64>> = (0..num_samples)
        .map(|i| {
            (0..num_otus)
                .map(|j| {
                    let v = ((i * 31 + j * 17) % 97) as f64;
                    if (i + j) % 7 == 0 { 0.0 } else { v }
                })
                .collect()
        })
        .collect();
    (samples, otus, counts)
}

fn bench_metrics(c: &mut Criterion) {
    let mut group = c.benchmark_group("alpha_diversity");
    for (n_samples, n_otus) in [(50, 500), (200, 2000), (1000, 5000)] {
        let (samples, otus, counts) = generate_matrix(n_samples, n_otus);
        for metric in [
            DiversityMetric::Shannon,
            DiversityMetric::Simpson,
            DiversityMetric::Chao1,
        ] {
            let plugin = AlphaDiversityPlugin::from_matrix(
                metric,
                samples.clone(),
                otus.clone(),
                counts.clone(),
            );
            group.bench_with_input(
                BenchmarkId::new(metric.name(), format!("{n_samples}x{n_otus}")),
                &plugin,
                |b, p| {
                    b.iter(|| {
                        let mut p = p.clone();
                        p.run().unwrap();
                        black_box(p.results().len())
                    })
                },
            );
        }
    }
    group.finish();
}

criterion_group!(benches, bench_metrics);
criterion_main!(benches);
