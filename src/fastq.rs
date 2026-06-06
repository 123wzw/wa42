use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use anyhow::{Result, Context};

#[derive(Debug, Clone)]
pub struct FastqRecord {
    pub header: String,
    pub sequence: Vec<u8>,
    pub plus: String,
    pub quality: Vec<u8>,
}

impl FastqRecord {
    pub fn new(header: String, sequence: Vec<u8>, plus: String, quality: Vec<u8>) -> Self {
        Self {
            header,
            sequence,
            plus,
            quality,
        }
    }

    pub fn len(&self) -> usize {
        self.sequence.len()
    }

    pub fn is_empty(&self) -> bool {
        self.sequence.is_empty()
    }
}

pub struct FastqReader {
    reader: BufReader<File>,
}

impl FastqReader {
    pub fn new(path: &str) -> Result<Self> {
        let file = File::open(path)
            .with_context(|| format!("Failed to open input file: {}", path))?;
        let reader = BufReader::new(file);
        Ok(Self { reader })
    }

    pub fn read_all(&mut self) -> Result<Vec<FastqRecord>> {
        let mut records = Vec::new();
        let mut line = String::new();

        loop {
            line.clear();
            let bytes_read = self.reader.read_line(&mut line)
                .with_context(|| "Failed to read header line")?;
            
            if bytes_read == 0 {
                break;
            }

            let header = line.trim_end_matches(&['\r', '\n'][..]).to_string();
            if header.is_empty() {
                continue;
            }

            line.clear();
            self.reader.read_line(&mut line)
                .map_err(|_e| anyhow::anyhow!("Unexpected end of file: missing sequence line"))?;
            let sequence = line.trim_end_matches(&['\r', '\n'][..]).to_string();

            line.clear();
            self.reader.read_line(&mut line)
                .map_err(|_e| anyhow::anyhow!("Unexpected end of file: missing plus line"))?;
            let plus = line.trim_end_matches(&['\r', '\n'][..]).to_string();

            line.clear();
            self.reader.read_line(&mut line)
                .map_err(|_e| anyhow::anyhow!("Unexpected end of file: missing quality line"))?;
            let quality = line.trim_end_matches(&['\r', '\n'][..]).to_string();

            records.push(FastqRecord::new(
                header,
                sequence.as_bytes().to_vec(),
                plus,
                quality.as_bytes().to_vec(),
            ));
        }

        Ok(records)
    }
}

pub struct FastqWriter {
    writer: BufWriter<File>,
}

impl FastqWriter {
    pub fn new(path: &str) -> Result<Self> {
        let file = File::create(path)
            .with_context(|| format!("Failed to create output file: {}", path))?;
        let writer = BufWriter::new(file);
        Ok(Self { writer })
    }

    pub fn write_record(&mut self, record: &FastqRecord) -> Result<()> {
        writeln!(self.writer, "{}", record.header)?;
        writeln!(self.writer, "{}", String::from_utf8_lossy(&record.sequence))?;
        writeln!(self.writer, "{}", record.plus)?;
        writeln!(self.writer, "{}", String::from_utf8_lossy(&record.quality))?;
        Ok(())
    }

    pub fn write_all(&mut self, records: &[FastqRecord]) -> Result<()> {
        for record in records {
            self.write_record(record)?;
        }
        self.writer.flush()?;
        Ok(())
    }
}
