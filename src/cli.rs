use crate::constants::CLI_HEADINGS;
use clap::{Parser, ValueEnum};

use crate::constants::{IDENTITY_THRESHOLDS, ID_THRESHOLD_ITERS};

#[derive(Parser, Debug)]
#[command(
    name = "myloasm",
    about = "myloasm - high-resolution metagenomic assembly with noisy long reads. See online documentation for full options. \n\nEXAMPLE (Nanopore R10): myloasm nanopore_reads.fq.gz -o output_directory -t 50",
    version,
    author
)]
#[derive(Default, Clone)]
pub struct Cli {
    /// Input read file(s) -- multiple files are concatenated
    #[arg(num_args = 1.., required = true, value_name = "FASTQ/FASTA (.gz)")]
    pub input_files: Vec<String>,

    /// (DEFAULT) R10 nanopore mode for sup/hac data (> ~97% median accuracy). Specifying this flag does not do anything for now.
    #[arg(long, help_heading = CLI_HEADINGS[0])]
    pub nano_r10: bool,

    /// R9 (old nanopore) mode for low (~90%) accuracy reads. Experimental.
    #[arg(long, help_heading = CLI_HEADINGS[0], hide = true)]
    pub nano_r9: bool,

    /// PacBio HiFi mode -- assumes less chimericism and higher accuracy.
    #[arg(long, help_heading = CLI_HEADINGS[0])]
    pub hifi: bool,

    /// Output directory for results; created if it does not exist
    #[arg(short, long, default_value = "myloasm-out")]
    pub output_dir: String,

    /// Number of threads to use for processing
    #[arg(short, long, default_value = "20")]
    pub threads: usize,

    /// Do not dump large intermediate data to disk (intermediate data is useful for rerunning)
    #[arg(long)]
    pub clean_dir: bool,

    /// Count k-mers with `myloasm-kmc-v1` (installed separately; see https://github.com/bluenote-1577/myloasm-kmc). Faster and uses less RAM than the built-in counter; recommended for large complex metagenomes like soil and sediment datasets.
    #[arg(long, help_heading = CLI_HEADINGS[1], conflicts_with = "kmc_stranded_db")]
    pub kmc: bool,

    /// RAM budget in GB for --kmc
    #[arg(long, default_value_t = 12, help_heading = CLI_HEADINGS[1], value_name = "GB")]
    pub kmc_ram: usize,

    /// Load k-mer counts from a stranded database made by `myloasm-kmc-v1` instead of counting (same k). Lets a run that died after k-mer counting skip that stage. Standard KMC databases are not accepted.
    #[arg(long, help_heading = CLI_HEADINGS[1], hide = true, value_name = "PATH")]
    pub kmc_stranded_db: Option<String>,

    /// Compression ratio (1/c k-mers selected).
    #[arg(long, default_value = "11", help_heading = CLI_HEADINGS[1], hide = true)]
    pub c: usize,

    /// Compression ratio (1/c k-mers selected). Default is -c 11.
    #[arg(short, long, default_value = None, help_heading = CLI_HEADINGS[1])]
    pub compression: Option<usize>,

    /// Use DFS-based back-safety search in graph cleaning (v2). Default is BFS-based (v1).
    #[arg(long, default_value_t = true, help_heading = CLI_HEADINGS[1], hide = true)]
    pub dfs_back_search: bool,

    /// Use a minimal perfect hash map for the minimizer index (experimental).
    #[arg(long, default_value_t = true, help_heading = CLI_HEADINGS[1], hide = true)]
    pub use_mph: bool,

    /// Disallow reads with < % identity for graph building (estimated from base qualities)
    #[arg(long, default_value_t=90., help_heading = CLI_HEADINGS[1])]
    pub quality_value_cutoff: f64,

    /// Minimum overlap length for graph construction
    #[arg(long, default_value_t=500, help_heading = CLI_HEADINGS[1])]
    pub min_ol: usize,

    /// Bloom filter size in GB. Increase for massive datasets if initial k-mer counting is a bottleneck (default: automatic estimation)
    #[arg(short, long, help_heading = CLI_HEADINGS[1])]
    pub bloom_filter_size: Option<f64>,

    /// More aggressive filtering of low-abundance k-mers. May save some memory, but lead to non-deterministic results.
    #[arg(long, help_heading = CLI_HEADINGS[1])]
    pub aggressive_bloom: bool,

    /// New mode: trim windows during polishing. Takes slightly longer, may incrementally improve polishing for some datasets.
    #[arg(long, default_value_t=true, help_heading = CLI_HEADINGS[1], hide = true)]
    pub new_polish_trimming: bool,

    /// Experimental: homopolymer-compressed polishing. Compresses runs before POA, then expands using weighted-mode run lengths from read alignments.
    #[arg(long, help_heading = CLI_HEADINGS[1], hide = true)]
    pub hpc: bool,

    /// Experimental: use abpoa instead of spoa for POA consensus.
    #[arg(long, help_heading = CLI_HEADINGS[1], hide = true)]
    pub abpoa: bool,

    /// Allow for parallel graph resolution of bridged repeats. This will make the assembly slightly worse, but may resolve a bottleneck for huge, complex (> 150 Gbp) metagenomes.
    #[arg(long, help_heading = CLI_HEADINGS[1], hide = true)]
    pub parallel_graph_bridging: bool,

    /// Remove highest frequency k-mers (1 / this).
    #[arg(long, default_value_t=100000, help_heading = CLI_HEADINGS[1])]
    pub high_freq_kmer_threshold: usize,

    /// Disallow reads with < % identity for polishing (set to > 0 otherwise polishing may stall)
    #[arg(long, default_value_t=75., help_heading = CLI_HEADINGS[1], hide = true)]
    pub min_qual_polishing: f64,

    /// Verbosity level. Warning: trace is very verbose
    #[arg(short, long, value_enum, default_value = "debug")]
    pub log_level: LogLevel,

    /// Output contigs with >= this number of reads
    #[arg(long, default_value_t = 1, help_heading = "Output thresholds")]
    pub min_reads_contig: usize,

    /// Remove singleton contigs with <= this estimated coverage depth (DP1 coverage; 99% identity coverage)
    #[arg(long, default_value_t = 3., help_heading = "Output thresholds")]
    pub singleton_coverage_threshold: f64,

    /// Remove contigs with <= this estimated coverage depth and <= 2 reads (DP1 coverage; 99% identity coverage)
    #[arg(long, default_value_t = 1., help_heading = "Output thresholds")]
    pub secondary_coverage_threshold: f64,

    /// Remove all contigs with <= this estimated coverage depth (DP1 coverage; 99% identity coverage)
    #[arg(long, default_value=None, help_heading = "Output thresholds")]
    pub absolute_coverage_threshold: Option<f64>,

    /// Mark contigs with >= this average nucleotide identity (ANI) to a larger contig as alternate
    #[arg(long, default_value_t = 99.0, help_heading = "Output thresholds")]
    pub dereplication_ani: f32,

    /// Mark contigs with > 90% aligned, < this length, and >= --dereplication-ani as alternate
    #[arg(long, default_value_t = 500_000., help_heading = "Output thresholds")]
    pub dereplication_length: f32,

    /// No polishing (not recommended)
    #[arg(long, default_value_t=false, help_heading = CLI_HEADINGS[2], hide = true)]
    pub no_polish: bool,

    /// Disable usage of SNPmers (not recommended)
    #[arg(long, default_value_t=false, help_heading = CLI_HEADINGS[2], hide = true)]
    pub no_snpmers: bool,

    /// Disable rescue of small circular contigs lost to tandem concatemer reads (e.g. plasmid multimers)
    #[arg(long, default_value_t = false, help_heading = CLI_HEADINGS[4], hide = true)]
    pub disable_concatemer_rescue: bool,

    /// Minimum number of reads recruited to a monomer before the concatemer rescue re-assembles it
    #[arg(long, default_value_t = 10, help_heading = CLI_HEADINGS[4], hide = true)]
    pub concatemer_min_reads: usize,

    /// Also keep rescued circles that are only "circular-possibly" after polishing (lower depth; less confident)
    #[arg(long, default_value_t = false, help_heading = CLI_HEADINGS[4], hide = true)]
    pub concatemer_allow_possibly_circular: bool,

    /// Disable retrieval of small circular contigs represented by two-node cycles
    #[arg(long, default_value_t = false, help_heading = CLI_HEADINGS[4], hide = true)]
    pub disable_two_cycle_retrieval: bool,

    /// Batch size of indexing for read-to-read mapping and overlap stage. Higher = faster, but more memory.
    #[arg(long, default_value_t=1_000_000, help_heading =CLI_HEADINGS[3], hide = true)]
    pub read_map_batch_size: usize,

    /// Snpmer identity threshold for containment and strict overlaps
    #[arg(long, default_value_t=IDENTITY_THRESHOLDS[ID_THRESHOLD_ITERS - 1] * 100., help_heading =CLI_HEADINGS[3], hide = true)]
    pub snpmer_threshold_strict: f64,

    /// Snpmer identity threshold for relaxed overlaps
    #[arg(long, default_value_t=IDENTITY_THRESHOLDS[0] * 100., help_heading =CLI_HEADINGS[3], hide = true)]
    pub snpmer_threshold_lax: f64,

    /// Binomial test error parameter for relaxed overlaps
    #[arg(long, default_value_t=0.025, help_heading =CLI_HEADINGS[3], hide = true)]
    pub snpmer_error_rate_lax: f64,

    /// Binomial test error parameter strict overlaps
    #[arg(long, default_value_t=0.00, help_heading =CLI_HEADINGS[3], hide = true)]
    pub snpmer_error_rate_strict: f64,

    /// Relaxed compression ratio during containment; k-mers are subsampled 0 mod this
    #[arg(long, default_value_t=4, help_heading = CLI_HEADINGS[3], hide = true)]
    pub contain_subsample_rate: usize,

    /// Cut overlaps with > (c * this) number of bases between minimizers on average
    #[arg(long, default_value_t=8., help_heading =CLI_HEADINGS[3], hide = true)]
    pub absolute_minimizer_cut_ratio: f64,

    /// Cut overlaps with > (this) times more bases between minimizers than the best overlap on average
    #[arg(long, default_value_t=5., help_heading =CLI_HEADINGS[3], hide = true)]
    pub relative_minimizer_cut_ratio: f64,

    /// Base bubble popping length threshold; this gets multiplied by 5-30x during progressive graph cleaning
    #[arg(long, default_value_t=50000, help_heading = CLI_HEADINGS[4], hide = true)]
    pub small_bubble_threshold: usize,

    /// Cut z-edges that are < this times smaller than the adjacent overlaps
    #[arg(long, default_value_t=1.0, help_heading = CLI_HEADINGS[4], hide = true)]
    pub z_edge_threshold: f64,

    /// Base length of tip to remove; this gets multiplied by 5-30x during simplification
    #[arg(long, default_value_t = 20000, help_heading = CLI_HEADINGS[4], hide = true)]
    pub tip_length_cutoff: usize,

    /// Base length of tip to remove during heavy simplification;
    #[arg(long, default_value_t = 100000, help_heading = CLI_HEADINGS[4], hide = true)]
    pub tip_length_cutoff_heavy: usize,

    /// Number of reads in tips to remove; this gets multiplied by 5-30x during simplification
    #[arg(long, default_value_t = 3, help_heading = CLI_HEADINGS[4], hide = true)]
    pub tip_read_cutoff: usize,

    /// Number of reads in tips to remove during heavy simplification
    #[arg(long, default_value_t = 5, help_heading = CLI_HEADINGS[4], hide = true)]
    pub tip_read_cutoff_heavy: usize,

    // ------ HIDDEN ARGUMENTS -----
    /// K-mer size (must be odd and < 24)
    #[arg(short, long, default_value = "21", help_heading = CLI_HEADINGS[1], hide = true)]
    pub kmer_size: usize,

    /// Soft clips with < this # of bases are allowed for alignment
    #[arg(long, default_value_t=300, help_heading = CLI_HEADINGS[3], hide = true)]
    pub maximal_end_fuzz: usize,

    /// Maximum bubble length to pop; keep alternates
    #[arg(long, default_value_t=500000, help_heading = CLI_HEADINGS[4], hide = true)]
    pub max_bubble_threshold: usize,

    /// Print this markdown document
    #[arg(long, hide = true)]
    pub markdown_help: bool,
}

#[derive(Debug, Copy, Clone, PartialEq, Eq, ValueEnum)]
pub enum LogLevel {
    Error,
    Warn,
    Info,
    Debug,
    Trace,
}

#[derive(Debug, Copy, Clone, PartialEq, Eq, ValueEnum)]
pub enum Preset {
    Error,
    Warn,
    Info,
    Debug,
    Trace,
}

impl Default for LogLevel {
    fn default() -> Self {
        LogLevel::Debug
    }
}

impl Cli {
    pub fn log_level_filter(&self) -> log::LevelFilter {
        match self.log_level {
            LogLevel::Error => log::LevelFilter::Error,
            LogLevel::Warn => log::LevelFilter::Warn,
            LogLevel::Info => log::LevelFilter::Info,
            LogLevel::Debug => log::LevelFilter::Debug,
            LogLevel::Trace => log::LevelFilter::Trace,
        }
    }

    pub fn to_string(&self) -> String {
        format!("{:?}", self)
    }
}
