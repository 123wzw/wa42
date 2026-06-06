mod fastq;
mod corrector;
mod quality;

use std::env;
use std::process;
use anyhow::Result;
use std::time::Instant;

use fastq::{FastqReader, FastqWriter};
use corrector::{KmerCorrector, DEFAULT_K, DEFAULT_THRESHOLD, DEFAULT_BATCH_SIZE};
use quality::{QualityMetrics, CorrectionReport};

struct Cli {
    input: String,
    output: String,
    report: String,
    k: usize,
    threshold: usize,
    batch_size: usize,
}

impl Cli {
    fn parse() -> Result<Self> {
        let args: Vec<String> = env::args().collect();
        let mut input = None;
        let mut output = None;
        let mut report = "correction_report.txt".to_string();
        let mut k = DEFAULT_K;
        let mut threshold = DEFAULT_THRESHOLD;
        let mut batch_size = DEFAULT_BATCH_SIZE;

        let mut i = 1;
        while i < args.len() {
            match args[i].as_str() {
                "-h" | "--help" => {
                    Self::print_help();
                    process::exit(0);
                }
                "-i" | "--input" => {
                    i += 1;
                    if i >= args.len() {
                        anyhow::bail!("Missing value for --input");
                    }
                    input = Some(args[i].clone());
                }
                "-o" | "--output" => {
                    i += 1;
                    if i >= args.len() {
                        anyhow::bail!("Missing value for --output");
                    }
                    output = Some(args[i].clone());
                }
                "-r" | "--report" => {
                    i += 1;
                    if i >= args.len() {
                        anyhow::bail!("Missing value for --report");
                    }
                    report = args[i].clone();
                }
                "-k" => {
                    i += 1;
                    if i >= args.len() {
                        anyhow::bail!("Missing value for -k");
                    }
                    k = args[i].parse()?;
                }
                "-t" | "--threshold" => {
                    i += 1;
                    if i >= args.len() {
                        anyhow::bail!("Missing value for --threshold");
                    }
                    threshold = args[i].parse()?;
                }
                "--batch-size" => {
                    i += 1;
                    if i >= args.len() {
                        anyhow::bail!("Missing value for --batch-size");
                    }
                    batch_size = args[i].parse()?;
                }
                _ => {
                    anyhow::bail!("Unknown argument: {}", args[i]);
                }
            }
            i += 1;
        }

        let input = input.ok_or_else(|| anyhow::anyhow!("Missing required argument: --input"))?;
        let output = output.ok_or_else(|| anyhow::anyhow!("Missing required argument: --output"))?;

        Ok(Self { input, output, report, k, threshold, batch_size })
    }

    fn print_help() {
        println!("FASTQ Error Correction Tool");
        println!();
        println!("Usage: fastq-corrector [OPTIONS]");
        println!();
        println!("Options:");
        println!("  -i, --input <FILE>       Input FASTQ file path (required)");
        println!("  -o, --output <FILE>      Output corrected FASTQ file path (required)");
        println!("  -r, --report <FILE>      Quality report output file path [default: correction_report.txt]");
        println!("  -k <SIZE>                K-mer size for correction (must be odd) [default: 11]");
        println!("  -t, --threshold <NUM>    Frequency threshold for k-mer voting [default: 2]");
        println!("  --batch-size <NUM>       Batch size for processing reads [default: 10000]");
        println!("  -h, --help               Print help information");
    }
}

fn main() -> Result<()> {
    let cli = Cli::parse()?;

    if cli.k % 2 == 0 {
        anyhow::bail!("K-mer size must be odd, got: {}", cli.k);
    }

    println!("========================================");
    println!("  FASTQ Error Correction Tool");
    println!("========================================");
    println!();
    println!("Input file: {}", cli.input);
    println!("Output file: {}", cli.output);
    println!("Report file: {}", cli.report);
    println!("K-mer size: {}", cli.k);
    println!("Threshold: {}", cli.threshold);
    println!("Batch size: {}", cli.batch_size);
    println!();

    let start = Instant::now();

    println!("[1/5] Reading input FASTQ file...");
    let mut reader = FastqReader::new(&cli.input)?;
    let mut original_records = reader.read_all()?;
    println!("  Read {} reads", original_records.len());

    println!("[2/5] Building k-mer index (using FxHashMap + parallel)...");
    let mut corrector = KmerCorrector::new(cli.k, cli.threshold);
    corrector.build_kmer_index(&original_records);
    let (kmer_count, kmer_total_occurrences, kmer_avg_freq) = corrector.kmer_stats();
    println!("  Indexed {} distinct k-mers", kmer_count);

    println!("[3/5] Calculating pre-correction quality metrics...");
    let metrics_before = QualityMetrics::from_records(&original_records);

    println!("[4/5] Correcting reads in batches (parallel)...");
    let mut writer = FastqWriter::new(&cli.output)?;
    let total_reads = original_records.len();
    let mut total_corrected_bases = 0usize;
    let mut processed = 0usize;

    let mut after_total_reads = 0usize;
    let mut after_total_bases = 0usize;
    let mut after_q20_bases = 0usize;
    let mut after_q30_bases = 0usize;
    let mut after_total_quality = 0u64;
    let mut after_gc_bases = 0usize;

    while !original_records.is_empty() {
        let take_count = std::cmp::min(cli.batch_size, original_records.len());
        let batch: Vec<_> = original_records.drain(0..take_count).collect();

        let batch_size = batch.len();
        let corrected_batch = corrector.correct_batch(&batch);

        for (orig, corr) in batch.iter().zip(corrected_batch.iter()) {
            for (a, b) in orig.sequence.iter().zip(corr.sequence.iter()) {
                if a != b {
                    total_corrected_bases += 1;
                }
            }
        }

        for record in &corrected_batch {
            after_total_reads += 1;
            after_total_bases += record.quality.len();

            for &q in &record.quality {
                let phred = (q as i32) - 33;
                after_total_quality += phred as u64;
                if phred >= 20 {
                    after_q20_bases += 1;
                }
                if phred >= 30 {
                    after_q30_bases += 1;
                }
            }

            for &b in &record.sequence {
                let b = b.to_ascii_uppercase();
                if b == b'G' || b == b'C' {
                    after_gc_bases += 1;
                }
            }
        }

        writer.write_all(&corrected_batch)?;
        processed += batch_size;
        println!("  Processed {}/{} reads", processed, total_reads);
    }

    drop(original_records);

    let metrics_after = QualityMetrics {
        total_reads: after_total_reads,
        total_bases: after_total_bases,
        q20_bases: after_q20_bases,
        q30_bases: after_q30_bases,
        q20_ratio: if after_total_bases > 0 { after_q20_bases as f64 / after_total_bases as f64 } else { 0.0 },
        q30_ratio: if after_total_bases > 0 { after_q30_bases as f64 / after_total_bases as f64 } else { 0.0 },
        avg_quality: if after_total_bases > 0 { after_total_quality as f64 / after_total_bases as f64 } else { 0.0 },
        gc_content: if after_total_bases > 0 { after_gc_bases as f64 / after_total_bases as f64 } else { 0.0 },
    };

    println!("[5/5] Generating quality report...");
    let report = CorrectionReport {
        before: metrics_before,
        after: metrics_after,
        kmer_count,
        kmer_total_occurrences,
        kmer_avg_freq,
        corrected_bases: total_corrected_bases,
        k: cli.k,
        threshold: cli.threshold,
    };

    report.write_to_file(&cli.report)?;
    println!();

    report.print_console()?;

    let duration = start.elapsed();
    println!("Total time: {:.2?}", duration);
    println!();
    println!("Done! Corrected FASTQ written to: {}", cli.output);
    println!("Report written to: {}", cli.report);

    Ok(())
}
