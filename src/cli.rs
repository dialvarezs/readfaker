use clap::Parser;
use clap::builder::styling::{AnsiColor, Effects, Styles};
use console::style;
use std::fmt::Display;
use std::path::PathBuf;

use crate::utils::Quantity;

fn get_styles() -> Styles {
    Styles::styled()
        .header(AnsiColor::Cyan.on_default() | Effects::BOLD)
        .usage(AnsiColor::Cyan.on_default() | Effects::BOLD)
        .literal(AnsiColor::Green.on_default() | Effects::BOLD)
        .placeholder(AnsiColor::Yellow.on_default())
}

#[derive(Parser)]
#[command(
    name = "readfaker",
    version,
    about = "Simulate Oxford Nanopore reads with realistic quality profiles",
    long_about = None,
    styles = get_styles()
)]
pub struct Cli {
    /// Reference sequences (FASTA format) to sample reads from
    #[arg(short = 'r', long, value_name = "FASTA")]
    pub reference: PathBuf,

    /// Input file to extract quality and length models (FASTQ or BAM)
    #[arg(short = 'i', long, value_name = "FILE")]
    pub input: PathBuf,

    /// Output file for simulated reads (FASTQ or BAM, detected by extension)
    #[arg(short = 'o', long, value_name = "FILE")]
    pub output: PathBuf,

    /// Number of reads to generate
    #[arg(short = 'n', long, default_value = "100000")]
    pub num_reads: usize,

    /// Amount of sequence to generate instead of a number of reads: mean depth over
    /// the whole reference (e.g. 50x) or bases (e.g. 1.5G, 500M, 250K, 250000)
    #[arg(
        short = 'q',
        long,
        value_name = "QUANTITY",
        conflicts_with = "num_reads"
    )]
    pub quantity: Option<Quantity>,

    /// Relative abundance of each reference sequence (TSV: sequence id, abundance).
    /// Sequences are picked in proportion to length times abundance
    #[arg(short = 'a', long, value_name = "TSV")]
    pub abundance: Option<PathBuf>,

    /// Random seed for reproducibility
    #[arg(short = 's', long)]
    pub seed: Option<u64>,

    /// Number of compression threads (default: 4, use 0 for auto-detection)
    #[arg(long = "compression-threads", default_value = "4")]
    pub compression_threads: usize,

    /// BGZF compression level for output, 0-12 (higher = smaller but slower)
    #[arg(long = "compression-level", default_value = "2", value_parser = clap::value_parser!(u8).range(0..=12))]
    pub compression_level: u8,

    /// Fraction of errors that are substitutions (default: 0.59)
    #[arg(long, value_name = "RATE")]
    pub error_sub: Option<f64>,

    /// Fraction of errors that are insertions (default: 0.18)
    #[arg(long, value_name = "RATE")]
    pub error_ins: Option<f64>,

    /// Fraction of errors that are deletions (default: 0.23)
    #[arg(long, value_name = "RATE")]
    pub error_del: Option<f64>,

    /// Probability of extending an insertion by one more base (default: 0.26)
    #[arg(long, value_name = "RATE")]
    pub error_ins_ext: Option<f64>,

    /// Probability of extending a deletion by one more base (default: 0.34)
    #[arg(long, value_name = "RATE")]
    pub error_del_ext: Option<f64>,

    /// Treat all reference sequences as circular, so reads can span the end and start of a contig
    #[arg(long)]
    pub circular: bool,

    /// Fraction of reads that are chimeras, joining two fragments from unrelated positions
    #[arg(long, value_name = "RATE", default_value_t = 0.0)]
    pub chimera_rate: f64,

    /// Don't write each read's origin (contig:start-end:strand) as the XO tag
    #[arg(long)]
    pub no_origin: bool,

    /// Enable verbose output
    #[arg(short, long)]
    pub verbose: bool,
}

/// Formatting utilities for console output
pub mod fmt {
    use super::*;

    pub fn header(text: impl Display) -> String {
        style(text).bold().cyan().to_string()
    }

    /// Format a parameter with proper alignment (width must account for raw text length)
    pub fn param_aligned(text: &str, width: usize) -> String {
        format!(
            "{:<width$}",
            style(text).bold(),
            width = width + style(text).to_string().len() - text.len()
        )
    }

    pub fn progress(text: impl Display) -> String {
        format!("{} {}", style("→").cyan(), style(text).dim())
    }

    pub fn success(text: impl Display) -> String {
        format!("{} {}", style("✓").green().bold(), style(text).green())
    }
}
