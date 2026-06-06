use std::fs::File;
use std::io::Write;
use anyhow::Result;
use crate::fastq::FastqRecord;

#[derive(Debug, Clone)]
pub struct QualityMetrics {
    pub total_reads: usize,
    pub total_bases: usize,
    pub q20_bases: usize,
    pub q30_bases: usize,
    pub q20_ratio: f64,
    pub q30_ratio: f64,
    pub avg_quality: f64,
    pub gc_content: f64,
}

impl QualityMetrics {
    pub fn from_records(records: &[FastqRecord]) -> Self {
        let mut total_bases = 0usize;
        let mut q20_bases = 0usize;
        let mut q30_bases = 0usize;
        let mut total_quality = 0u64;
        let mut gc_bases = 0usize;

        for record in records {
            total_bases += record.quality.len();

            for &q in &record.quality {
                let phred = (q as i32) - 33;
                total_quality += phred as u64;
                if phred >= 20 {
                    q20_bases += 1;
                }
                if phred >= 30 {
                    q30_bases += 1;
                }
            }

            for &b in &record.sequence {
                let b = b.to_ascii_uppercase();
                if b == b'G' || b == b'C' {
                    gc_bases += 1;
                }
            }
        }

        let total_reads = records.len();
        let q20_ratio = if total_bases > 0 { q20_bases as f64 / total_bases as f64 } else { 0.0 };
        let q30_ratio = if total_bases > 0 { q30_bases as f64 / total_bases as f64 } else { 0.0 };
        let avg_quality = if total_bases > 0 { total_quality as f64 / total_bases as f64 } else { 0.0 };
        let gc_content = if total_bases > 0 { gc_bases as f64 / total_bases as f64 } else { 0.0 };

        Self {
            total_reads,
            total_bases,
            q20_bases,
            q30_bases,
            q20_ratio,
            q30_ratio,
            avg_quality,
            gc_content,
        }
    }
}

#[derive(Debug, Clone)]
pub struct CorrectionReport {
    pub before: QualityMetrics,
    pub after: QualityMetrics,
    pub kmer_count: usize,
    pub kmer_total_occurrences: usize,
    pub kmer_avg_freq: f64,
    pub corrected_bases: usize,
    pub k: usize,
    pub threshold: usize,
}

impl CorrectionReport {
    pub fn new(
        before: QualityMetrics,
        after: QualityMetrics,
        kmer_count: usize,
        kmer_total_occurrences: usize,
        kmer_avg_freq: f64,
        k: usize,
        threshold: usize,
        original_records: &[FastqRecord],
        corrected_records: &[FastqRecord],
    ) -> Self {
        let mut corrected_bases = 0usize;
        for (orig, corr) in original_records.iter().zip(corrected_records.iter()) {
            for (a, b) in orig.sequence.iter().zip(corr.sequence.iter()) {
                if a != b {
                    corrected_bases += 1;
                }
            }
        }

        Self {
            before,
            after,
            kmer_count,
            kmer_total_occurrences,
            kmer_avg_freq,
            corrected_bases,
            k,
            threshold,
        }
    }

    pub fn write_to_file(&self, path: &str) -> Result<()> {
        let mut file = File::create(path)?;
        self.write(&mut file)
    }

    pub fn write<W: Write>(&self, writer: &mut W) -> Result<()> {
        writeln!(writer, "========================================")?;
        writeln!(writer, "   FASTQ Error Correction Report        ")?;
        writeln!(writer, "========================================")?;
        writeln!(writer)?;

        writeln!(writer, "--- Correction Parameters ---")?;
        writeln!(writer, "K-mer size (k): {}", self.k)?;
        writeln!(writer, "Frequency threshold: {}", self.threshold)?;
        writeln!(writer)?;

        writeln!(writer, "--- K-mer Statistics ---")?;
        writeln!(writer, "Distinct k-mers: {}", self.kmer_count)?;
        writeln!(writer, "Total k-mer occurrences: {}", self.kmer_total_occurrences)?;
        writeln!(writer, "Average k-mer frequency: {:.2}", self.kmer_avg_freq)?;
        writeln!(writer)?;

        writeln!(writer, "--- Read Counts ---")?;
        writeln!(writer, "Reads before correction: {}", self.before.total_reads)?;
        writeln!(writer, "Reads after correction:  {}", self.after.total_reads)?;
        writeln!(writer, "Change: {}", if self.before.total_reads == self.after.total_reads {
            "no change".to_string()
        } else {
            format!("{}", (self.after.total_reads as i64) - (self.before.total_reads as i64))
        })?;
        writeln!(writer)?;

        writeln!(writer, "--- Base Counts ---")?;
        writeln!(writer, "Total bases before: {}", self.before.total_bases)?;
        writeln!(writer, "Total bases after:  {}", self.after.total_bases)?;
        writeln!(writer, "Corrected bases:    {}", self.corrected_bases)?;
        writeln!(writer)?;

        writeln!(writer, "--- Quality Metrics (Before) ---")?;
        writeln!(writer, "Q20 bases: {} ({:.2}%)", self.before.q20_bases, self.before.q20_ratio * 100.0)?;
        writeln!(writer, "Q30 bases: {} ({:.2}%)", self.before.q30_bases, self.before.q30_ratio * 100.0)?;
        writeln!(writer, "Average quality: {:.2}", self.before.avg_quality)?;
        writeln!(writer, "GC content: {:.2}%", self.before.gc_content * 100.0)?;
        writeln!(writer)?;

        writeln!(writer, "--- Quality Metrics (After) ---")?;
        writeln!(writer, "Q20 bases: {} ({:.2}%)", self.after.q20_bases, self.after.q20_ratio * 100.0)?;
        writeln!(writer, "Q30 bases: {} ({:.2}%)", self.after.q30_bases, self.after.q30_ratio * 100.0)?;
        writeln!(writer, "Average quality: {:.2}", self.after.avg_quality)?;
        writeln!(writer, "GC content: {:.2}%", self.after.gc_content * 100.0)?;
        writeln!(writer)?;

        writeln!(writer, "--- Quality Improvements ---")?;
        let q20_improvement = (self.after.q20_ratio - self.before.q20_ratio) * 100.0;
        let q30_improvement = (self.after.q30_ratio - self.before.q30_ratio) * 100.0;
        let avg_quality_improvement = self.after.avg_quality - self.before.avg_quality;
        writeln!(writer, "Q20 ratio change: {:+.2}%", q20_improvement)?;
        writeln!(writer, "Q30 ratio change: {:+.2}%", q30_improvement)?;
        writeln!(writer, "Average quality change: {:+.2}", avg_quality_improvement)?;
        writeln!(writer)?;

        writeln!(writer, "========================================")?;
        Ok(())
    }

    pub fn print_console(&self) -> Result<()> {
        self.write(&mut std::io::stdout())
    }
}
