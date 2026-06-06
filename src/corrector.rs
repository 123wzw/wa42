use rustc_hash::FxHashMap;
use rayon::prelude::*;
use crate::fastq::FastqRecord;

pub const DEFAULT_K: usize = 11;
pub const DEFAULT_THRESHOLD: usize = 2;
pub const DEFAULT_BATCH_SIZE: usize = 10000;

pub struct KmerCorrector {
    k: usize,
    threshold: usize,
    kmer_counts: FxHashMap<Vec<u8>, usize>,
}

impl KmerCorrector {
    pub fn new(k: usize, threshold: usize) -> Self {
        Self {
            k,
            threshold,
            kmer_counts: FxHashMap::default(),
        }
    }

    pub fn build_kmer_index(&mut self, records: &[FastqRecord]) {
        let partial_counts: Vec<FxHashMap<Vec<u8>, usize>> = records
            .par_chunks(1000)
            .map(|chunk| {
                let mut local_counts = FxHashMap::default();
                for record in chunk {
                    let seq = &record.sequence;
                    if seq.len() < self.k {
                        continue;
                    }

                    for i in 0..=seq.len() - self.k {
                        let kmer = &seq[i..i + self.k];
                        let is_valid = kmer.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'));
                        if is_valid {
                            let normalized: Vec<u8> = kmer.iter().map(|&b| b.to_ascii_uppercase()).collect();
                            *local_counts.entry(normalized).or_insert(0) += 1;
                        }
                    }
                }
                local_counts
            })
            .collect();

        for partial in partial_counts {
            for (kmer, count) in partial {
                *self.kmer_counts.entry(kmer).or_insert(0) += count;
            }
        }
    }

    pub fn correct_read(&self, record: &FastqRecord) -> FastqRecord {
        let seq = &record.sequence;
        let qual = &record.quality;

        if seq.len() < self.k {
            return record.clone();
        }

        let half_k = self.k / 2;
        let mut corrected_seq = seq.clone();
        let mut corrected_qual = qual.clone();

        for pos in 0..seq.len() {
            if pos < half_k || pos >= seq.len() - half_k {
                continue;
            }

            let start = pos - half_k;
            let end = pos + half_k + 1;
            let current_kmer = &seq[start..end];

            let is_valid = current_kmer.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'));
            if !is_valid {
                continue;
            }

            let normalized: Vec<u8> = current_kmer.iter().map(|&b| b.to_ascii_uppercase()).collect();
            let current_count = *self.kmer_counts.get(&normalized).unwrap_or(&0);

            let original_base = normalized[half_k];
            let mut corrected = false;

            if current_count < self.threshold {
                let mut best_base = original_base;
                let mut best_count = current_count;

                for &base in &[b'A', b'C', b'G', b'T'] {
                    if base == original_base {
                        continue;
                    }

                    let mut candidate_kmer = normalized.clone();
                    candidate_kmer[half_k] = base;

                    let count = *self.kmer_counts.get(&candidate_kmer).unwrap_or(&0);
                    if count > best_count {
                        best_count = count;
                        best_base = base;
                    }
                }

                if best_count >= self.threshold {
                    corrected_seq[pos] = best_base;
                    if corrected_qual[pos] < b'!' + 30 {
                        corrected_qual[pos] = b'!' + 30;
                    }
                    corrected = true;
                }
            }

            if !corrected {
                let phred = (corrected_qual[pos] as i32) - 33;
                if phred < 20 {
                    if let Some(context_base) = Self::context_based_correction(&corrected_seq, pos) {
                        if context_base != original_base {
                            corrected_seq[pos] = context_base;
                            if corrected_qual[pos] < b'!' + 25 {
                                corrected_qual[pos] = b'!' + 25;
                            }
                        }
                    }
                }
            }
        }

        FastqRecord::new(
            record.header.clone(),
            corrected_seq,
            record.plus.clone(),
            corrected_qual,
        )
    }

    fn context_based_correction(seq: &[u8], pos: usize) -> Option<u8> {
        let window_size = 3;
        if pos < window_size || pos + window_size >= seq.len() {
            return None;
        }

        let mut context_bases = Vec::new();

        for i in (pos - window_size)..pos {
            context_bases.push(seq[i].to_ascii_uppercase());
        }
        for i in (pos + 1)..=(pos + window_size) {
            context_bases.push(seq[i].to_ascii_uppercase());
        }

        let mut counts = FxHashMap::default();
        for &base in &context_bases {
            if matches!(base, b'A' | b'C' | b'G' | b'T') {
                *counts.entry(base).or_insert(0) += 1;
            }
        }

        if counts.is_empty() {
            return None;
        }

        let mut max_count = 0;
        let mut max_base = None;

        for (&base, &count) in &counts {
            if count > max_count {
                max_count = count;
                max_base = Some(base);
            }
        }

        let context_total: usize = counts.values().sum();
        let consensus_threshold = (context_total as f64 * 0.6) as usize;
        if max_count >= consensus_threshold && max_count >= 3 {
            max_base
        } else {
            None
        }
    }

    pub fn correct_all(&self, records: &[FastqRecord]) -> Vec<FastqRecord> {
        records.par_iter()
            .map(|record| self.correct_read(record))
            .collect()
    }

    pub fn correct_batch(&self, records: &[FastqRecord]) -> Vec<FastqRecord> {
        self.correct_all(records)
    }

    pub fn kmer_stats(&self) -> (usize, usize, f64) {
        let total_kmers = self.kmer_counts.len();
        let total_occurrences: usize = self.kmer_counts.values().sum();
        let avg_freq = if total_kmers > 0 {
            total_occurrences as f64 / total_kmers as f64
        } else {
            0.0
        };
        (total_kmers, total_occurrences, avg_freq)
    }
}
