mod timing;
use timing::PipelineTimer;

use bincode;
use clap::Parser;
use flexi_logger::style;
use flexi_logger::{DeferredNow, Duplicate, FileSpec, Record};
use fxhash::FxHashMap;
use fxhash::FxHashSet;
use myloasm::cli;
use myloasm::concatemer;
use myloasm::constants::*;
use myloasm::graph::GraphNode;
use myloasm::kmc;
use myloasm::kmer_comp;
use myloasm::map_processing;
use myloasm::mapping;
use myloasm::polishing_mod;
use myloasm::seq_parse;
use myloasm::skani_dereplicate;
use myloasm::small_genomes;
use myloasm::twin_graph;
use myloasm::twin_graph::OverlapConfig;
use myloasm::types;
use myloasm::types::HeavyCutOptions;
use myloasm::types::OverlapAdjMap;
use myloasm::unitig;
use myloasm::unitig::NodeSequence;
use myloasm::utils::*;
use rayon::prelude::*;
use std::fs::File;
use std::io::BufReader;
use std::io::IsTerminal;
use std::io::BufWriter;
use std::path::Path;
use std::path::PathBuf;
use std::time::Instant;
use sysinfo::System;
use tikv_jemallocator::Jemalloc;

#[global_allocator]
static GLOBAL: Jemalloc = Jemalloc;

fn main() {
    let total_start_time = Instant::now();
    let mut args = cli::Cli::parse();

    let output_dir = initialize_setup(&mut args);

    log::info!("Starting assembly...");
    let mut timer = PipelineTimer::new();

    // Step 1: Process k-mers, count k-mers, and get SNPmers
    let mut kmer_info = timer.measure("Step 1: get_kmers_and_snpmers", || {
        get_kmers_and_snpmers(&args, &output_dir)
    });
    log_memory_usage(true, "STAGE 1: Obtained SNPmers");

    // Step 2: Get twin reads using k-mer information
    let cleaning_unitig_temp = Path::new(&args.output_dir).join("0-cleaning_and_unitigs");
    std::fs::create_dir_all(&cleaning_unitig_temp)
        .expect("Could not create temp directory for cleaning and unitigs");
    let twin_read_container = timer.measure("Step 2: get_twin_reads", || {
        get_twin_reads_from_kmer_info(&mut kmer_info, &args, &output_dir, &cleaning_unitig_temp)
    });

    let twin_reads = &twin_read_container.twin_reads;
    log_memory_usage(true, "STAGE 3: Obtained clean twin reads");

    let graph_dir = Path::new(&args.output_dir).join("assembly_graphs");
    std::fs::create_dir_all(&graph_dir).expect("Could not create temp directory for graphs");

    // Steps 3–7: overlaps → unitig graph → cleaning → progressive coverage filter.
    // Checkpoint: skip all of this if a serialized contig graph already exists.
    let contig_graph_bin_path = output_dir.join("binary_temp").join("contig_graph.bin");
    let mut contig_graph;
    if args.input_files == [MAGIC_EXIST_STRING] && contig_graph_bin_path.exists() {
        contig_graph = timer.measure("Steps 3-7 (loaded from cache)", || {
            bincode::deserialize_from(BufReader::new(File::open(&contig_graph_bin_path).unwrap()))
                .unwrap()
        });
        log::info!("Loaded contig graph from file.");
    } else {
        // Step 3: Get overlaps between outer twin reads and construct raw unitig graph
        let overlaps = timer.measure("Step 3: get_overlaps", || {
            get_overlaps_from_twin_reads(
                &twin_read_container,
                &args,
                &cleaning_unitig_temp,
                &output_dir,
            )
        });

        // Step 4: Construct raw unitig graph
        let (mut unitig_graph, overlap_adj_map) = timer.measure("Step 4: build_graph", || {
            unitig::UnitigGraph::from_overlaps(
                &twin_read_container.twin_reads,
                overlaps,
                Some(&twin_read_container.outer_indices),
                Some(&cleaning_unitig_temp),
                &args,
            )
        });
        log_memory_usage(true, "Obtained unitig graph from overlaps");

        let out_file = graph_dir.join("unitig_graph-0.gfa");
        unitig_graph.to_gfa(out_file, true, true, &twin_reads, &args);

        // Step 5: First round of cleaning. Progressive cleaning: tips, bubbles, bridged repeats
        let light_cleaning_temp_dir = Path::new(&args.output_dir).join("1-light_resolve");
        std::fs::create_dir_all(&light_cleaning_temp_dir)
            .expect("Could not create temp directory for light cleaning");
        timer.measure("Step 5: light_cleaning", || {
            light_progressive_cleaning(
                &mut unitig_graph,
                &twin_reads,
                &args,
                &light_cleaning_temp_dir,
                &graph_dir,
                true,
            );
        });

        // Step 6: Second round of progressive cleaning; more aggressive.
        let heavy_cleaning_temp_dir = Path::new(&args.output_dir).join("2-heavy_path_resolve");
        std::fs::create_dir_all(&heavy_cleaning_temp_dir)
            .expect("Could not create temp directory for heavy cleaning");

        timer.measure("Step 6: heavy_cleaning", || {
            heavy_clean_with_walk(
                &mut unitig_graph,
                &twin_reads,
                &overlap_adj_map,
                &args,
                &heavy_cleaning_temp_dir,
                &graph_dir,
            );
        });

        // Step 6.5: Walk tip/bubble cleanup + small circular contig retrieval
        timer.measure("Step 6.5: walk_tip_bubble + small_genomes", || {
            walk_tip_bubble(
                &mut unitig_graph,
                twin_reads,
                args.tip_length_cutoff * 30,
                args.tip_read_cutoff * 30,
                1_000_000,
                usize::MAX,
                Some(5),
                &heavy_cleaning_temp_dir,
                true,
                &args,
            );
            if !args.disable_two_cycle_retrieval {
                small_genomes::two_cycle_retrieval(
                    &mut unitig_graph,
                    &twin_reads,
                    &args,
                    &heavy_cleaning_temp_dir,
                );
            } else {
                log::info!("Two-cycle retrieval disabled by command-line option.");
            }
        });
        let out_file = graph_dir.join("small_and_tip_bubble-3.gfa");
        unitig_graph.to_gfa(out_file, true, true, &twin_reads, &args);

        // Step 7: Progressive coverage filter
        contig_graph = timer.measure("Step 7: progressive_coverage_contigs", || {
            progressive_coverage_contigs_circular(
                unitig_graph,
                &twin_reads,
                &args,
                &heavy_cleaning_temp_dir,
                &output_dir,
            )
        });

        if !args.clean_dir {
            bincode::serialize_into(
                BufWriter::new(File::create(&contig_graph_bin_path).unwrap()),
                &contig_graph,
            )
            .unwrap();
        }
    }

    log_memory_usage(true, "STAGE 4: Obtained unpolished contigs from graph");

    // Step 8: Align reads back to graph. TODO consensus and etc.
    let mut get_seq_config = types::GetSequenceInfoConfig::default();
    get_seq_config.dna_seq_info = true;
    get_seq_config.blunted = false;
    contig_graph.get_sequence_info(&twin_reads, &get_seq_config);

    // Step 8.25: Find small circular elements that were lost because a tandem concatemer read
    // contained all of their reads, and re-assemble them on a copy of their reads. Contigs and
    // reads are not changed here; the circles are polished and merged in after step 10.
    // The circles only enter the output in step 10.5, so there is nothing to do without polishing.
    let concatemer_rescue = if !args.disable_concatemer_rescue && !args.no_polish {
        let rescue_dir = Path::new(&args.output_dir).join("2-heavy_path_resolve");
        std::fs::create_dir_all(&rescue_dir)
            .expect("Could not create temp directory for concatemer rescue");
        timer.measure("Step 8.25: concatemer_rescue", || {
            concatemer::rescue_lost_concatemers(
                &contig_graph,
                &twin_read_container.twin_reads,
                &kmer_info,
                &rescue_dir,
                &args,
            )
        })
    } else {
        None
    };
    let twin_reads = &twin_read_container.twin_reads;
    let num_reads = twin_reads.len();

    // Step 8.5: Dereplicate small contigs
    log_memory_usage(true, "Dereplicating spurious contigs...");
    let mapping_dir = Path::new(&args.output_dir).join("3-mapping");
    std::fs::create_dir_all(&mapping_dir).expect("Could not create temp directory for mapping");

    timer.measure("Step 8.5: map_to_dereplicate", || {
        mapping::map_to_dereplicate(
            &mut contig_graph,
            &kmer_info,
            &twin_reads,
            &mapping_dir,
            &args,
        );
    });
    contig_graph.get_sequence_info(&twin_reads, &get_seq_config);

    log_memory_usage(true, "STAGE 4.5: Dereplicated spurious contigs");
    contig_graph.print_statistics(&args);

    if log::log_enabled!(log::Level::Trace) || !args.clean_dir {
        contig_graph.to_fasta(mapping_dir.join("final_contigs_nopolish.fa"), &args);
    }

    if args.no_polish {
        log::warn!("No polishing requested. This is not recommended.");
        timer.write_tsv(&output_dir.join("timing_steps.tsv"));
        log::info!("Total time elapsed is {:?}", total_start_time.elapsed());
        return;
    }

    contig_graph.to_gfa(
        output_dir.join("final_contig_graph.gfa"),
        true,
        false,
        &twin_reads,
        &args,
    );

    // Step 9: Align reads back to graph and take consensuses
    log::info!("Beginning final alignment of reads to graph...");
    let start = Instant::now();
    timer.measure("Step 9: map_reads_to_unitigs", || {
        mapping::map_reads_to_unitigs(
            &mut contig_graph,
            &kmer_info,
            &twin_reads,
            &mapping_dir,
            &args,
        );
    });
    log_memory_usage(true, "STAGE 5: Mapped reads to contigs");

    log::info!(
        "Time elapsed for aligning reads to graph is {:?}",
        start.elapsed()
    );

    // Step 9.5: Analyze coverage and filter low-quality unitigs
    log::info!("Analyzing coverage and filtering low-quality unitigs...");
    let coverage_start = Instant::now();
    timer.measure("Step 9.5: filter_low_coverage_unitigs", || {
        map_processing::filter_low_coverage_unitigs(&mut contig_graph, &mapping_dir, &args);
    });
    log::info!(
        "Time elapsed for coverage filtering is {:?}",
        coverage_start.elapsed()
    );

    log::info!("Polishing final contigs...");
    timer.measure("Step 10: polish_assembly", || {
        polishing_mod::polish_assembly(contig_graph, twin_read_container.twin_reads, &args);
    });
    log::info!("Time elapsed for polishing is {:?}", start.elapsed());

    let rescued_circles = match concatemer_rescue {
        Some(rescue) => timer.measure("Step 10.5: polish_rescued_concatemers", || {
            concatemer::polish_rescued_concatemers(rescue, &kmer_info, num_reads, &args)
        }),
        None => vec![],
    };

    log::info!("Dereplicating polished contigs with skani...");
    skani_dereplicate::dereplicate_with_skani(POLISHED_CONTIGS_NAME, &rescued_circles, &args);

    let etc_dir = Path::new(&args.output_dir).join("misc");
    std::fs::create_dir_all(&etc_dir).expect("Could not create temp directory for misc files");
    timer.write_tsv(&etc_dir.join("timing_steps.tsv"));

    log::info!(
        "Assembly completed. Total time elapsed is {:?}",
        total_start_time.elapsed()
    );
}

fn my_own_format_colored(
    w: &mut dyn std::io::Write,
    now: &mut DeferredNow,
    record: &Record,
) -> Result<(), std::io::Error> {
    let mut paintlevel = record.level();
    if paintlevel == log::Level::Info {
        paintlevel = log::Level::Debug;
    }
    write!(
        w,
        "({}) {} [{}] {}",
        now.format(TS_DASHES_BLANK_COLONS_DOT_BLANK),
        style(paintlevel).paint(record.level().to_string()),
        record.module_path().unwrap_or(""),
        &record.args()
    )
}

fn my_own_format(
    w: &mut dyn std::io::Write,
    now: &mut DeferredNow,
    record: &Record,
) -> Result<(), std::io::Error> {
    write!(
        w,
        "({}) {} [{}] {}",
        now.format(TS_DASHES_BLANK_COLONS_DOT_BLANK),
        record.level(),
        record.module_path().unwrap_or(""),
        &record.args()
    )
}

fn initialize_setup(args: &mut cli::Cli) -> PathBuf {
    if args.markdown_help {
        let markdown_options = clap_markdown::MarkdownOptions::default();
        markdown_options.show_table_of_contents(true);
        clap_markdown::print_help_markdown::<cli::Cli>();
        std::process::exit(0);
    }

    for file in &args.input_files {
        if !Path::new(file).exists() && file != MAGIC_EXIST_STRING {
            eprintln!(
                "ERROR [myloasm] Input file {} does not exist. Exiting.",
                file
            );
            std::process::exit(1);
        }
    }

    let output_dir = Path::new(args.output_dir.as_str());

    if !output_dir.exists() {
        std::fs::create_dir_all(output_dir).expect("Could not create output directory. Exiting.");
    } else {
        if !output_dir.is_dir() {
            eprintln!(
                "ERROR [myloasm] Output directory specified by `-o` exists and is not a directory."
            );
            std::process::exit(1);
        }
    }

    let binary_temp_dir = output_dir.join("binary_temp");
    if !binary_temp_dir.exists() {
        std::fs::create_dir_all(&binary_temp_dir)
            .expect("Could not create temp directory for binary files");
    } else {
        if !binary_temp_dir.is_dir() {
            panic!("Could not create temp directory for binary files. Exiting.");
        }
    }

    // Initialize logger with CLI-specified level
    let log_spec = format!("{},skani=info", args.log_level_filter().to_string());
    let filespec = FileSpec::default()
        .directory(output_dir)
        .basename("myloasm");

    if std::io::stdout().is_terminal() && std::io::stderr().is_terminal() {
        flexi_logger::Logger::try_with_str(log_spec)
            .expect("Something went wrong with logging")
            .log_to_file(filespec) // write logs to file
            .duplicate_to_stderr(Duplicate::Info) // print warnings and errors also to the console
            .format(my_own_format_colored) // use a simple colored format
            .format_for_files(my_own_format)
            .start()
            .expect("Something went wrong with creating log file");
    }

    else{
        flexi_logger::Logger::try_with_str(log_spec)
            .expect("Something went wrong with logging")
            .log_to_file(filespec) // write logs to file
            .duplicate_to_stderr(Duplicate::Info) // print warnings and errors also to the console
            .format(my_own_format) // use a simple colored format
            .format_for_files(my_own_format)
            .start()
            .expect("Something went wrong with creating log file");
    }

    let cli_args: Vec<String> = std::env::args().collect();
    log::info!("COMMAND: {}", cli_args.join(" "));
    log::info!("VERSION: {}", env!("CARGO_PKG_VERSION"));
    log::info!(
        "SYSTEM NAME: {}",
        System::name().unwrap_or(format!("Unknown"))
    );
    log::info!(
        "SYSTEM HOST NAME: {}",
        System::host_name().unwrap_or(format!("Unknown"))
    );
    //log::debug!("BINARY BUILD DATE: {}",  built_info::BUILT_TIME_UTC);
    // The built info is available in the `built` module

    // Validate k-mer size
    if args.kmer_size % 2 == 0 {
        log::error!("K-mer size must be odd");
        std::process::exit(1);
    }
    // Initialize thread pool, bigger stack size because sorting k-mers fails otherwise...
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .stack_size(16 * 1024 * 1024)
        .build_global()
        .unwrap();

    if args.nano_r9 {
        args.snpmer_error_rate_lax = 0.05;
        args.contain_subsample_rate = 2;
        args.kmer_size = 17;
        args.c = 7;
        args.absolute_minimizer_cut_ratio = 50.;
        args.relative_minimizer_cut_ratio = 10.;
        args.min_reads_contig = 2;
    }

    if args.hifi {
        log::info!("HiFi mode enabled. Setting -c to {}.", args.c);
    }

    if let Some(compression) = args.compression{
        args.c = compression;
    }

    return output_dir.to_path_buf();
}

fn exit_with_error<T>(message: String) -> T {
    log::error!("{}", message);
    std::process::exit(1);
}

fn get_kmers_and_snpmers(args: &cli::Cli, output_dir: &PathBuf) -> types::KmerGlobalInfo {
    let saved_input = args.input_files == [MAGIC_EXIST_STRING];

    let binary_temp_dir = output_dir.join("binary_temp");
    let snpmer_info_path = binary_temp_dir.join("snpmer_info.bin");

    let kmer_info;
    if saved_input {
        if !snpmer_info_path.exists() {
            log::error!("No input files provided. See --help for usage.");
            std::process::exit(1);
        }
    }

    if saved_input && snpmer_info_path.exists() {
        kmer_info =
            bincode::deserialize_from(BufReader::new(File::open(snpmer_info_path).unwrap()))
                .unwrap();
        log::info!("Loaded snpmer info from file.");
    } else {
        let start = Instant::now();
        let big_kmer_map = if let Some(db) = &args.kmc_stranded_db {
            log::info!("Using precomputed k-mer count database at {}", db);
            kmc::load::split_kmers_from_db(Path::new(db), args.kmer_size)
                .unwrap_or_else(exit_with_error)
        } else if args.kmc {
            kmc::split_kmers_via_disk_count(args, output_dir).unwrap_or_else(exit_with_error)
        } else {
            seq_parse::read_to_split_kmers(args.kmer_size, args.threads, args)
        };
        log::info!(
            "Time elapsed in for counting k-mers is: {:?}",
            start.elapsed()
        );

        let start = Instant::now();
        //kmer_info = kmer_comp::get_snpmers(big_kmer_map, args.kmer_size, &args);
        kmer_info = kmer_comp::get_snpmers_inplace_sort(big_kmer_map, args.kmer_size, &args);
        log::info!(
            "Time elapsed in for parsing snpmers is: {:?}",
            start.elapsed()
        );

        if !args.clean_dir {
            bincode::serialize_into(
                BufWriter::new(File::create(snpmer_info_path).unwrap()),
                &kmer_info,
            )
            .unwrap();
        }
        // The database written by --kmc only serves to restart a run that died before this
        // point; the SNPmer checkpoint replaces it from here on.
        if args.kmc {
            kmc::remove_disk_count_db(output_dir);
        }
    }
    return kmer_info;
}

fn get_twin_reads_from_kmer_info(
    kmer_info: &mut types::KmerGlobalInfo,
    args: &cli::Cli,
    output_dir: &PathBuf,
    cleaning_temp_dir: &PathBuf,
) -> types::TwinReadContainer {
    let saved_input = args.input_files == [MAGIC_EXIST_STRING];
    let twin_read_container;
    let twin_read_bin_path = output_dir.join("binary_temp").join("twin_reads.bin");
    let twin_read_raw_path = output_dir.join("binary_temp").join("twin_reads_raw.bin");
    let huffman_bin_path = output_dir.join("binary_temp").join("huffman_tables.bin");

    if saved_input && huffman_bin_path.exists() {
        types::load_huffman_tables(&huffman_bin_path).unwrap();
        log::info!("Loaded Huffman tables from file.");
    }

    if saved_input && twin_read_bin_path.exists() {
        twin_read_container =
            bincode::deserialize_from(BufReader::new(File::open(twin_read_bin_path).unwrap()))
                .unwrap();
        log::info!("Loaded twin reads from file.");
    } else {
        // (1) read file, get twin reads
        log::info!("Getting twin reads from snpmers...");

        let twin_reads_raw;
        if !twin_read_raw_path.exists() || !saved_input {
            let twin_reads_raw_temp = kmer_comp::twin_reads_from_snpmers(kmer_info, &args);
            // Dump the raw twin reads to disk before cleaning for possible reruns

            if !args.clean_dir {
                bincode::serialize_into(
                    BufWriter::new(File::create(&twin_read_raw_path).unwrap()),
                    &twin_reads_raw_temp,
                )
                .unwrap();
                if let Err(e) = types::save_huffman_tables(&huffman_bin_path) {
                    log::warn!("Could not save Huffman tables: {}", e);
                }
            }
            twin_reads_raw = twin_reads_raw_temp;
            log::info!("Finished getting twin reads from snpmers and saved temporarily to disk.");
        } else {
            twin_reads_raw =
                bincode::deserialize_from(BufReader::new(File::open(&twin_read_raw_path).unwrap()))
                    .unwrap();
        }

        let num_reads = twin_reads_raw.len();
        log_memory_usage(true, "STAGE 1.5: Initially obtained dirty twin reads");

        // (2): removed contained reads
        log::info!("Removing contained reads - round 1...");
        let outer_read_indices_raw = twin_graph::remove_contained_reads_twin(
            None,
            None,
            &twin_reads_raw,
            true,
            cleaning_temp_dir,
            "all-cont-r1.txt.gz",
            &args,
        );

        // (3): map all reads to the outer (non-contained) reads and compute split plans
        log::info!("Mapping reads to non-contained (outer) reads - round 1...");
        let start = Instant::now();
        let split_plans = mapping::map_reads_to_outer_reads_efficient(
            &outer_read_indices_raw,
            &twin_reads_raw,
            &args,
            true,
        );
        log_memory_usage(true, "STAGE 2: Finished mapping reads to outer reads");

        // (4): split chimeric twin reads based on pre-computed split plans
        log::info!("Processing mappings to clean and split chimeric reads...");
        let (split_twin_reads, _split_outer_read_indices) =
            map_processing::apply_split_plans(twin_reads_raw, split_plans, cleaning_temp_dir);

        let num_non_chimera = split_twin_reads.iter().filter(|x| !x.split_chimera).count();
        let num_chimera = split_twin_reads.len() - num_non_chimera;
        let perc_chimera = num_chimera as f64 / split_twin_reads.len() as f64 * 100.0;

        log::info!(
            "Initial chimera detection: split {} possibly chimeric or noisy reads out of {} total reads ({:.2}%)",
            num_chimera,
            split_twin_reads.len(),
            perc_chimera
        );

        log::debug!(
            "Gained {} reads after splitting chimeras and mapping to outer reads in {:?}",
            split_twin_reads.len() as i64 - num_reads as i64,
            start.elapsed()
        );

        // (5): the splitted chimeric reads may be contained within the original reads, so we remove contained reads again
        log::info!("Removing contained reads after splitting ...");
        let outer_read_indices = twin_graph::remove_contained_reads_twin(
            //Some(split_outer_read_indices),
            None,
            None,
            &split_twin_reads,
            false,
            cleaning_temp_dir,
            "all-cont-r2.txt.gz",
            &args,
        );

        // (6): map all reads to the outer new reads, which may be rescued or split chimeric reads
        let start = Instant::now();
        let remap_indices = outer_read_indices
            .iter()
            .filter(|x| split_twin_reads[**x].min_depth_multi.is_none())
            .map(|x| *x)
            .collect::<Vec<_>>();
        log::info!(
            "Round 2: Mapping reads to {} candidate outer reads...",
            remap_indices.len()
        );
        let split_plans_round2 = mapping::map_reads_to_outer_reads_efficient(
            &remap_indices,
            &split_twin_reads,
            &args,
            true,
        );

        // (7): split the remapped reads again -- some of them may still be chimeric...
        let second_round_temp_dir = cleaning_temp_dir.join("remap_temp");
        std::fs::create_dir_all(&second_round_temp_dir)
            .expect("Could not create temp directory for remapping");
        log::info!("Round 2: Processing mappings...");
        let num_reads_after_split = split_twin_reads.len();
        let (mut split_twin_reads_final, split_outer_read_indices_semifinal) =
            map_processing::apply_split_plans(
                split_twin_reads,
                split_plans_round2,
                &second_round_temp_dir,
            );

        log::info!(
            "Round 2: Gained {} reads after splitting chimeras and mapping to outer reads in {:?}",
            split_twin_reads_final.len() as i64 - num_reads_after_split as i64,
            start.elapsed()
        );

        // (8): remove contained reads one last time
        log::info!("Round 2: Removing contained reads after splitting ...");
        let outer_read_indices = twin_graph::remove_contained_reads_twin(
            Some(split_outer_read_indices_semifinal.clone()),
            Some(split_outer_read_indices_semifinal),
            &split_twin_reads_final,
            false,
            &second_round_temp_dir,
            "all-cont-r3.txt.gz",
            &args,
        );

        // (9): Final map all reads to the outer new reads, which may be rescued or split chimeric reads
        let remap_indices_final = outer_read_indices
            .iter()
            .filter(|x| split_twin_reads_final[**x].min_depth_multi.is_none())
            .map(|x| *x)
            .collect::<Vec<_>>();
        log::info!(
            "Final round: Mapping reads to {} candidate outer reads...",
            remap_indices_final.len()
        );

        // Set break_chimeras to false to avoid over-splitting in the final round
        let split_plans_final = mapping::map_reads_to_outer_reads_efficient(
            &remap_indices_final,
            &split_twin_reads_final,
            &args,
            false,
        );

        // (10): fix the depths of the chimeric reads using pre-computed coverage stats
        for split_plan in split_plans_final.iter() {
            let chimeric_index = split_plan.read_index;
            let split_chimeric_read = &mut split_twin_reads_final[chimeric_index];

            // Apply the first (and only) coverage stats segment
            if let Some(cov_stats) = split_plan.coverage_stats.first() {
                split_chimeric_read.min_depth_multi = Some(cov_stats.min_depth_multi);
                split_chimeric_read.median_depth = Some(cov_stats.median_depth);
                split_chimeric_read.snpmer_id_threshold = Some(cov_stats.snpmer_id_threshold);

                // Percentage, not fractional
                assert!(split_chimeric_read.snpmer_id_threshold.unwrap() > 1.1);
            }
        }

        split_twin_reads_final.sort_by(|a, b| a.id.cmp(&b.id));

        split_twin_reads_final.par_iter_mut().for_each(|x| {
            x.compact();
            if x.min_depth_multi.is_some() {
                x.outer = true;
            }
        });

        // (11): remove bad reads that have nothing mapped to them (this can bug for a variety of reasons)
        let outer_and_have_coverage_indices = outer_read_indices
            .iter()
            .filter(|x| split_twin_reads_final[**x].min_depth_multi.is_some())
            .map(|x| *x)
            .collect::<Vec<_>>();

        twin_read_container = types::TwinReadContainer {
            twin_reads: split_twin_reads_final,
            outer_indices: outer_and_have_coverage_indices,
            tig_reads: vec![],
        };

        if !args.clean_dir {
            bincode::serialize_into(
                BufWriter::new(File::create(twin_read_bin_path).unwrap()),
                &twin_read_container,
            )
            .unwrap();

            // Remove twin_read_raw_path TODO
            if twin_read_raw_path.exists() {
                std::fs::remove_file(&twin_read_raw_path)
                    .expect("Could not remove raw twin reads file");
            }

            // Save Huffman tables alongside twin reads for reload
            if types::huffman_initialized() {
                if let Err(e) = types::save_huffman_tables(&huffman_bin_path) {
                    log::warn!("Could not save Huffman tables: {}", e);
                }
            }
        }
    }
    return twin_read_container;
}

fn get_overlaps_from_twin_reads(
    twin_read_container: &types::TwinReadContainer,
    args: &cli::Cli,
    temp_dir: &PathBuf,
    output_dir: &PathBuf,
) -> Vec<OverlapConfig> {
    let twin_reads = &twin_read_container.twin_reads;
    let outer_read_indices = &twin_read_container.outer_indices;
    let overlap_bin_path = output_dir.join("binary_temp").join("overlaps.bin");

    let overlaps;
    if args.input_files == [MAGIC_EXIST_STRING] && overlap_bin_path.exists() {
        overlaps = bincode::deserialize_from(BufReader::new(File::open(overlap_bin_path).unwrap()))
            .unwrap();
        log::info!("Loaded overlaps from file.");
    } else {
        log::info!("Getting overlaps between outer reads...");
        let overlaps_file_path = temp_dir.join("overlaps.txt.gz");
        let contained_file_path = temp_dir.join("contained_during_overlaps.txt.gz");
        let start = Instant::now();
        overlaps = twin_graph::get_overlaps_outer_reads_twin(
            &twin_reads,
            &outer_read_indices,
            &args,
            Some(&overlaps_file_path),
            Some(&contained_file_path),
        );
        log::info!(
            "Time elapsed for getting overlaps is: {:?}",
            start.elapsed()
        );
        log_memory_usage(
            true,
            &format!("Obtained {} overlaps between outer reads", overlaps.len()),
        );
        if !args.clean_dir {
            bincode::serialize_into(
                BufWriter::new(File::create(overlap_bin_path).unwrap()),
                &overlaps,
            )
            .unwrap();
        }
    }

    return overlaps;
}

fn light_progressive_cleaning(
    unitig_graph: &mut unitig::UnitigGraph,
    twin_reads: &Vec<types::TwinRead>,
    args: &cli::Cli,
    temp_dir: &PathBuf,
    graph_dir: &PathBuf,
    output_temp: bool,
) {
    log::info!("Initial light cleaning...");
    let get_seq_config = types::GetSequenceInfoConfig::default();

    let mut iteration = 1;
    let divider = 3;
    let max_attempts = 10;
    let max_dropcut_thresh = 0.50;

    //let safety_edge_cov_score_thresholds = [50., 25., 10.];
    let safety_edge_cov_score_thresholds = [1000000.];
    let bubble_length_cutoff = args.small_bubble_threshold;

    loop {
        log::debug!("LIGHT-CLEAN: Cleaning graph iteration {}", iteration);
        let mut size_graph = unitig_graph.nodes.len();
        let mut counter = 0;
        let tip_length_cutoff = args.tip_length_cutoff;
        let read_cutoff = args.tip_read_cutoff;

        //First iteration, with spurious haplotype edge removal
        // log::debug!("Starting first round of tip removal...");
        // unitig_graph.remove_tips(tip_length_cutoff, read_cutoff, false);
        // log::debug!("Tip removal done");
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        log::debug!("Starting first round of bubble removal...");
        unitig_graph.pop_bubbles(bubble_length_cutoff, None, false);
        log::debug!("Bubble removal done");
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        log::debug!("Removing low identity edges...");
        unitig_graph.remove_low_id_haplotype_edges(&args);
        log::debug!("Low identity edge removal doone");
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        unitig_graph.remove_tips(tip_length_cutoff, read_cutoff, false, args.c);
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);

        log::debug!("Finished first round of tip/bubble removal. Now iterating...");

        // unitig_graph.remove_singleton_lowcov_nodes(&args);
        // unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);

        // Remove tips
        loop {
            log::debug!("Loop {} of tip/bubble removal...", { counter });
            unitig_graph.remove_tips(tip_length_cutoff, read_cutoff, false, args.c);
            unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
            //unitig_graph.remove_caps();
            //unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
            unitig_graph.pop_bubbles(bubble_length_cutoff, None, false);
            unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);

            if unitig_graph.nodes.len() == size_graph {
                break;
            }

            size_graph = unitig_graph.nodes.len();
            counter += 1;
            if counter == max_attempts {
                break;
            }
        }

        if output_temp {
            if log::log_enabled!(log::Level::Trace) {
                unitig_graph.to_gfa(
                    temp_dir.join(format!("{}-tip_unitig_graph.gfa", iteration)),
                    true,
                    true,
                    &twin_reads,
                    &args,
                );
            }
        }

        // Pop bubbles
        unitig_graph.pop_bubbles(bubble_length_cutoff, None, false);
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        if output_temp {
            if log::log_enabled!(log::Level::Trace) {
                unitig_graph.to_gfa(
                    temp_dir.join(format!("{}-bubble_unitig_graph.gfa", iteration)),
                    true,
                    false,
                    &twin_reads,
                    &args,
                );
            }
        }

        //Cut bridged repeats; "drop" cuts
        log::debug!("LIGHT-CLEAN: Resolving bridged repeats...");
        let prebridge_file = temp_dir.join(format!("{}-pre_bridge_cuts.txt", iteration));
        let edge_safe_cov_threshold = safety_edge_cov_score_thresholds
            [(iteration - 1).min(safety_edge_cov_score_thresholds.len() - 1)];
        // EXPERIMENT: for early iterations (low ol_thresh), bypass Conditions 4/5
        // (tip-safety checks) in safely_cut_edge -- treat them as always safe, so only
        // the overlap-ratio/coverage-ratio gate (Condition 2) decides whether to cut.
        let ol_thresh_iter = max_dropcut_thresh / (divider as f64) * iteration as f64;
        let skip_tip_safety_this_iter = ol_thresh_iter < 0.20;
        unitig_graph.resolve_bridged_repeats(
            &args,
            ol_thresh_iter,
            None,
            Some(edge_safe_cov_threshold),
            prebridge_file,
            FORWARD_READ_SAFE_SEARCH_CUTOFF,
            args.tip_read_cutoff,
            100_000,
            skip_tip_safety_this_iter,
        );
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        if output_temp {
            unitig_graph.to_gfa(
                temp_dir.join(format!("{}-resolve_unitig_graph.gfa", iteration)),
                true,
                false,
                &twin_reads,
                &args,
            );
        }

        iteration += 1;
        if iteration == divider + 1 {
            break;
        }
    }

    let mut size_graph = unitig_graph.nodes.len();
    let mut counter = 0;
    loop {
        unitig_graph.remove_tips(args.tip_length_cutoff, args.tip_read_cutoff, false, args.c);
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        unitig_graph.pop_bubbles(args.small_bubble_threshold, None, false);
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        if unitig_graph.nodes.len() == size_graph {
            break;
        }
        size_graph = unitig_graph.nodes.len();
        counter += 1;
        if counter == max_attempts {
            break;
        }
    }
    if output_temp {
        unitig_graph.to_gfa(
            graph_dir.join("after_light_cleaning-1.gfa"),
            true,
            false,
            &twin_reads,
            &args,
        );
    }
}

fn get_contigs_from_progressive_coverage_circular(
    mut base_graph: unitig::UnitigGraph,
    mut graph_per_coverage: FxHashMap<usize, unitig::UnitigGraph>,
) -> unitig::UnitigGraph {
    let mut used_reads = FxHashSet::default();
    let mut covs = graph_per_coverage.keys().cloned().collect::<Vec<_>>();
    let mut newly_added_contigs = FxHashSet::default();
    covs.sort();

    // Iterate over indices separately to avoid borrowing conflicts
    for cov in covs.into_iter().rev() {
        let mut contigs_to_keep = FxHashSet::default();

        // First pass: identify contigs to keep
        for contig in graph_per_coverage[&cov].nodes.values() {
            if (contig.min_read_depth_multi.unwrap().iter().sum::<f64>()
                / (ID_THRESHOLD_ITERS as f64))
                >= cov as f64 * 2.0
            {
                let mut unused = true;

                for (read, _) in contig.read_indices_ori.iter() {
                    if used_reads.contains(read) {
                        unused = false;
                        break;
                    }
                }

                let circular = contig.is_circular_strict();

                if !unused || !circular {
                    continue;
                }

                contigs_to_keep.insert(contig.node_hash_id.clone());

                log::debug!(
                    "Keeping possibly circular contig u{} with covs {:?} of size {} at threshold {}",
                    contig.node_id,
                    contig.min_read_depth_multi.unwrap(),
                    contig.cut_length(),
                    cov
                );

                for (read, _) in contig.read_indices_ori.iter() {
                    used_reads.insert(read.clone());
                }
            }
        }

        // Second pass: remove nodes and non-circ edges from new graph
        let edges_to_remove = graph_per_coverage[&cov]
            .edges
            .iter()
            .enumerate()
            .filter(|(_, x)| {
                if x.is_none() {
                    return false;
                }
                let edge = x.as_ref().unwrap();
                if edge.from_unitig == edge.to_unitig {
                    return false;
                }
                return true;
            })
            .map(|x| x.0)
            .collect::<FxHashSet<_>>();

        graph_per_coverage
            .get_mut(&cov)
            .unwrap()
            .remove_edges(edges_to_remove);

        let contigs_to_remove: Vec<_> = graph_per_coverage[&cov]
            .nodes
            .keys()
            .filter(|x| !contigs_to_keep.contains(x))
            .cloned()
            .collect();

        graph_per_coverage
            .get_mut(&cov)
            .unwrap()
            .remove_nodes(&contigs_to_remove, false);

        //Have to do work in order to preserve indices during updates
        let mut new_node_hash_id_map = FxHashMap::default();
        for (count, node) in graph_per_coverage
            .get_mut(&cov)
            .unwrap()
            .nodes
            .values_mut()
            .enumerate()
        {
            for edge_index in node.in_edges_mut().iter_mut() {
                *edge_index += base_graph.edges.len();
            }
            for edge_index in node.out_edges_mut().iter_mut() {
                *edge_index += base_graph.edges.len();
            }

            let mut new_hash_id = count + base_graph.nodes.len();
            while base_graph.nodes.contains_key(&new_hash_id) {
                new_hash_id += base_graph.nodes.len();
            }
            new_node_hash_id_map.insert(node.node_hash_id, new_hash_id);
            node.node_hash_id = new_hash_id;
        }

        for edge_index in 0..graph_per_coverage[&cov].edges.len() {
            let edge_opt = &mut graph_per_coverage.get_mut(&cov).unwrap().edges[edge_index];
            if edge_opt.is_none() {
                continue;
            }
            let edge = &mut edge_opt.as_mut().unwrap();
            let from_unitig_clone = edge.from_unitig.clone();
            let to_unitig_clone = edge.to_unitig.clone();
            edge.from_unitig = new_node_hash_id_map[&from_unitig_clone];
            edge.to_unitig = new_node_hash_id_map[&to_unitig_clone];
        }

        base_graph.edges.extend(std::mem::take(
            &mut graph_per_coverage.get_mut(&cov).unwrap().edges,
        ));

        for (_, node) in std::mem::take(&mut graph_per_coverage.get_mut(&cov).unwrap().nodes) {
            if !newly_added_contigs.insert(node.node_hash_id) {
                panic!("Duplicate node hash id found");
            }
            base_graph.nodes.insert(node.node_hash_id, node);
        }
    }

    // Lastly: remove nodes from base that are contained in a circ contig
    let contigs_to_remove_base: Vec<_> = base_graph
        .nodes
        .iter()
        .filter(|(_, v)| {
            if newly_added_contigs.contains(&v.node_hash_id) {
                return false;
            }
            for (read_id, _) in v.read_indices_ori.iter() {
                if used_reads.contains(read_id) {
                    return true;
                }
            }
            return false;
        })
        .map(|x| x.0)
        .cloned()
        .collect();

    for contig in newly_added_contigs.iter() {
        let node = base_graph.nodes.get(contig).unwrap();
        log::trace!(
            "Should keep contig u{} with covs {:?} of size {}: hash id {}",
            node.node_id,
            node.min_read_depth_multi.unwrap(),
            node.cut_length(),
            node.node_hash_id
        );
    }

    //debug removed nodes
    for contig in contigs_to_remove_base.iter() {
        let node = base_graph.nodes.get(contig).unwrap();
        log::trace!(
            "Removing contig u{} with covs {:?} of size {}: hash id {}",
            node.node_id,
            node.min_read_depth_multi.unwrap(),
            node.cut_length(),
            node.node_hash_id
        );
    }

    base_graph.remove_nodes(&contigs_to_remove_base, false);

    base_graph.re_unitig();
    return base_graph;
}

fn _get_contigs_from_progressive_coverage_old(
    mut graph_per_coverage: FxHashMap<usize, unitig::UnitigGraph>,
    _args: &cli::Cli,
    _temp_dir: &PathBuf,
) -> unitig::UnitigGraph {
    let mut final_unitig_graph = unitig::UnitigGraph::new();
    let mut used_reads = FxHashSet::default();
    let mut covs = graph_per_coverage.keys().cloned().collect::<Vec<_>>();
    covs.sort();

    // Iterate over indices separately to avoid borrowing conflicts
    for cov in covs.into_iter().rev() {
        let mut contigs_to_keep = FxHashSet::default();

        // First pass: identify contigs to keep
        for contig in graph_per_coverage[&cov].nodes.values() {
            if (contig.min_read_depth_multi.unwrap().iter().sum::<f64>()
                / (ID_THRESHOLD_ITERS as f64))
                >= cov as f64 * 2.0
            {
                let mut unused = true;

                for (read, _) in contig.read_indices_ori.iter() {
                    if used_reads.contains(read) {
                        unused = false;
                        break;
                    }
                }

                if !unused {
                    continue;
                }

                contigs_to_keep.insert(contig.node_hash_id.clone());

                log::trace!(
                    "Keeping contig u{} with covs {:?} of size {} at threshold {}",
                    contig.node_id,
                    contig.min_read_depth_multi.unwrap(),
                    contig.cut_length(),
                    cov
                );

                for (read, _) in contig.read_indices_ori.iter() {
                    used_reads.insert(read.clone());
                }
            }
        }

        // Second pass: remove nodes
        let contigs_to_remove: Vec<_> = graph_per_coverage[&cov]
            .nodes
            .keys()
            .filter(|x| !contigs_to_keep.contains(x))
            .cloned()
            .collect();

        graph_per_coverage
            .get_mut(&cov)
            .unwrap()
            .remove_nodes(&contigs_to_remove, false);

        //Have to do work in order to preserve indices during updates
        let mut new_node_hash_id_map = FxHashMap::default();
        for (count, node) in graph_per_coverage
            .get_mut(&cov)
            .unwrap()
            .nodes
            .values_mut()
            .enumerate()
        {
            for edge_index in node.in_edges_mut().iter_mut() {
                *edge_index += final_unitig_graph.edges.len();
            }
            for edge_index in node.out_edges_mut().iter_mut() {
                *edge_index += final_unitig_graph.edges.len();
            }

            let new_hash_id = count + final_unitig_graph.nodes.len();
            new_node_hash_id_map.insert(node.node_hash_id, new_hash_id);
            node.node_hash_id = new_hash_id;
        }

        for edge_index in 0..graph_per_coverage[&cov].edges.len() {
            let edge_opt = &mut graph_per_coverage.get_mut(&cov).unwrap().edges[edge_index];
            if edge_opt.is_none() {
                continue;
            }
            let edge = &mut edge_opt.as_mut().unwrap();
            let from_unitig_clone = edge.from_unitig.clone();
            let to_unitig_clone = edge.to_unitig.clone();
            edge.from_unitig = new_node_hash_id_map[&from_unitig_clone];
            edge.to_unitig = new_node_hash_id_map[&to_unitig_clone];
        }

        final_unitig_graph.edges.extend(std::mem::take(
            &mut graph_per_coverage.get_mut(&cov).unwrap().edges,
        ));

        for (_, node) in std::mem::take(&mut graph_per_coverage.get_mut(&cov).unwrap().nodes) {
            final_unitig_graph.nodes.insert(node.node_hash_id, node);
        }
    }

    //Invalidate all non-circular edges -- otherwise we get weird joining artefacts.
    let mut remove_edge_set = FxHashSet::default();
    for (id, edge) in final_unitig_graph.edges.iter().enumerate() {
        if edge.is_none() {
            continue;
        }
        let edge = edge.as_ref().unwrap();
        if edge.from_unitig != edge.to_unitig {
            remove_edge_set.insert(id);
        }
        //Old implementation, required perfect circularization.
        // if !final_unitig_graph.nodes[&edge.from_unitig].is_circular()
        //     || !final_unitig_graph.nodes[&edge.to_unitig].is_circular()
        // {
        //     remove_edge_set.insert(id);
        // }
    }

    final_unitig_graph.remove_edges(remove_edge_set);
    final_unitig_graph.re_unitig();
    return final_unitig_graph;
}

fn heavy_clean_with_walk(
    unitig_graph: &mut unitig::UnitigGraph,
    twin_reads: &Vec<types::TwinRead>,
    overlap_adj_map: &OverlapAdjMap,
    args: &cli::Cli,
    temp_dir: &PathBuf,
    graph_dir: &PathBuf,
) {
    log::info!("Heavy graph cleaning...");
    let walk_edge_dir = temp_dir.join("walk_edges");
    std::fs::create_dir_all(&walk_edge_dir)
        .expect("Could not create temp directory for heavy cleaning");
    let mut save_removed;
    let temperatures = [2., 1.5, 1.0, 0.5];
    let ol_thresholds = [0.125, 0.25, 0.5];
    let aggressive_multipliers = [10, 15, 30];
    let mut size_graph = unitig_graph.nodes.len();
    let mut special_small;
    let samples = SAMPLES;
    //let steps_sizes = [5, 6, 7];
    let steps_sizes = [BEAM_STEPS, BEAM_STEPS, BEAM_STEPS];
    let safe_length_back = SAFE_LENGTH_BACK;
    let max_length_search = MAX_LENGTH_SEARCH;

    let get_seq_config = types::GetSequenceInfoConfig::default();
    let mut global_counter = 0;

    //Try switching temp/multiplier
    for temperature in temperatures {
        for (aggressive_i, &multiplier) in aggressive_multipliers.iter().enumerate() {
            let steps = steps_sizes[aggressive_i];
            //TODO
            if multiplier > 0 {
                save_removed = true;
            } else {
                save_removed = false;
            }

            if multiplier > 20 {
                special_small = true;
            } else {
                special_small = false;
            }

            let mut counter = 0;
            loop {
                let tip_length_cutoff_heavy = args.tip_length_cutoff_heavy;
                let tip_read_cutoff_heavy = args.tip_read_cutoff_heavy;
                let bubble_threshold_heavy =
                    (args.small_bubble_threshold * multiplier).min(1_000_000);
                remove_tips_until_stable(
                    unitig_graph,
                    twin_reads,
                    tip_length_cutoff_heavy,
                    tip_read_cutoff_heavy,
                    bubble_threshold_heavy,
                    usize::MAX,
                    Some(5),
                    temp_dir,
                    save_removed,
                    args,
                );

                let ind = counter.min(ol_thresholds.len() - 1);
                let ol_threshold = ol_thresholds[ind];

                unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
                if counter <= (ol_thresholds.len() - 1) {
                    unitig_graph.to_gfa(
                        temp_dir.join(format!(
                            "heavy-m{}-t{}-r{}.gfa",
                            multiplier, temperature, ol_threshold
                        )),
                        true,
                        false,
                        &twin_reads,
                        &args,
                    );
                }

                let strain_repeats = unitig_graph.get_strain_repeats(&overlap_adj_map, &args);

                let heavy_cut_options = HeavyCutOptions {
                    samples: samples,
                    temperature: temperature,
                    steps: steps,
                    max_forward: args.tip_length_cutoff * multiplier,
                    max_reads_forward: args.tip_read_cutoff * multiplier,
                    safe_length_back: safe_length_back,
                    ol_thresh: ol_threshold,
                    tip_threshold: args.tip_length_cutoff * multiplier,
                    strain_repeat_map: Some(&strain_repeats),
                    special_small: special_small,
                    max_length_search: max_length_search,
                    require_safety: true,
                    only_tips: false,
                    cut_tips: true,
                    debug: false,
                };

                let length_before_cut = unitig_graph.nodes.len();
                unitig_graph.random_walk_over_graph_and_cut(
                    args,
                    walk_edge_dir.join(format!(
                        "walk-edge-G{}-m{}-t{}-r{}.txt",
                        global_counter, multiplier, temperature, ol_threshold
                    )),
                    heavy_cut_options,
                );

                let length_after_cut = unitig_graph.nodes.len();
                log::debug!(
                    "WALK-CLEAN: Cut {} nodes at multiplier {}, temperature {}, and threshold {}",
                    length_before_cut - length_after_cut,
                    multiplier,
                    temperature,
                    ol_threshold
                );
                unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);

                counter += 1;

                if unitig_graph.nodes.len() == size_graph && counter >= ol_thresholds.len() {
                    break;
                }
                size_graph = unitig_graph.nodes.len();
                global_counter += 1;
            }
        }
    }

    unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
    unitig_graph.to_gfa(
        graph_dir.join("after_walk_heavy_cleaned-2.gfa"),
        true,
        true,
        &twin_reads,
        &args,
    );
}

fn _heavy_cleaning(
    unitig_graph: &mut unitig::UnitigGraph,
    twin_reads: &Vec<types::TwinRead>,
    args: &cli::Cli,
    temp_dir: &PathBuf,
) {
    log::info!("Heavy graph cleaning...");
    let get_seq_config = types::GetSequenceInfoConfig::default();
    let mut size_graph = unitig_graph.nodes.len();
    let mut counter = 0;
    //let cov_score_thresholds = [20., 10., 5., 3., 2.];
    let cov_score_thresholds = [20., 10.];
    //let ratio_length_thresholds = [0.25, 0.5, 0.75];
    let ratio_length_thresholds = [0.25, 0.5];
    let safety_edge_cov_score_thresholds = [100000000.];

    let save_tips = false;
    loop {
        let ind = counter.min(cov_score_thresholds.len() - 1);
        let ind_ratio = counter.min(ratio_length_thresholds.len() - 1);
        let ind_edge_safety_ratio = counter.min(safety_edge_cov_score_thresholds.len() - 1);
        let tip_length_cutoff_heavy = args.tip_length_cutoff * 5;
        let tip_read_cutoff_heavy = args.tip_read_cutoff;
        let bubble_threshold_heavy = args.max_bubble_threshold;

        remove_tips_until_stable(
            unitig_graph,
            twin_reads,
            tip_length_cutoff_heavy,
            tip_read_cutoff_heavy,
            bubble_threshold_heavy,
            usize::MAX,
            None,
            temp_dir,
            save_tips,
            args,
        );

        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        unitig_graph.to_gfa(
            temp_dir.join(format!("heavy-{}-clean_unitig_graph.gfa", counter)),
            true,
            false,
            &twin_reads,
            &args,
        );

        unitig_graph.resolve_bridged_repeats(
            &args,
            ratio_length_thresholds[ind_ratio],
            Some(cov_score_thresholds[ind] as f64),
            Some(safety_edge_cov_score_thresholds[ind_edge_safety_ratio]),
            temp_dir.join(format!("f{}-resolve_unitig_graph.txt", counter)),
            args.tip_length_cutoff * 5,
            args.tip_read_cutoff * 5,
            300_000,
            false,
        );
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        unitig_graph.to_gfa(
            temp_dir.join(format!("heavy-{}-resolve_unitig_graph.gfa", counter)),
            true,
            false,
            &twin_reads,
            &args,
        );
        if unitig_graph.nodes.len() == size_graph {
            break;
        }
        size_graph = unitig_graph.nodes.len();
        counter += 1;
    }

    unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);

    unitig_graph.to_gfa(
        temp_dir.join("after_heavy.gfa"),
        true,
        true,
        &twin_reads,
        &args,
    );
}

fn walk_tip_bubble(
    unitig_graph: &mut unitig::UnitigGraph,
    twin_reads: &Vec<types::TwinRead>,
    walk_tip_length_cutoff: usize,
    walk_tip_read_cutoff: usize,
    max_bubble_threshold: usize,
    max_bubble_tigs: usize,
    max_attempts: Option<usize>,
    temp_dir: &PathBuf,
    save_tips: bool,
    args: &cli::Cli,
) {
    let get_seq_config = types::GetSequenceInfoConfig::default();
    let mut size_graph = unitig_graph.nodes.len();
    let mut counter = 0;
    loop {
        if let Some(max_attempts) = max_attempts {
            if counter == max_attempts {
                break;
            }
        }
        let heavy_cut_options = HeavyCutOptions {
            samples: SAMPLES,
            temperature: 0.5,
            steps: 2,
            max_forward: walk_tip_length_cutoff,
            max_reads_forward: walk_tip_read_cutoff,
            safe_length_back: SAFE_LENGTH_BACK,
            ol_thresh: 0.99,
            tip_threshold: walk_tip_length_cutoff,
            strain_repeat_map: None,
            special_small: false,
            max_length_search: 200_000,
            require_safety: true,
            only_tips: true, // ONLY TIPS
            cut_tips: true,
            debug: true,
        };

        unitig_graph.random_walk_over_graph_and_cut(
            args,
            temp_dir.join(format!("walk_for_tip_clean-{}.txt", counter)),
            heavy_cut_options,
        );
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);

        unitig_graph.pop_bubbles(max_bubble_threshold, Some(max_bubble_tigs), save_tips);
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        unitig_graph.cut_z_edges(args);
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);

        //unitig_graph.cut_z_edges_circular_only(args);
        //unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        if unitig_graph.nodes.len() == size_graph {
            break;
        }
        size_graph = unitig_graph.nodes.len();
        counter += 1;
    }
}

fn remove_tips_until_stable(
    unitig_graph: &mut unitig::UnitigGraph,
    twin_reads: &Vec<types::TwinRead>,
    tip_length_cutoff: usize,
    tip_read_cutoff: usize,
    max_bubble_threshold: usize,
    max_bubble_tigs: usize,
    max_attempts: Option<usize>,
    _temp_dir: &PathBuf,
    save_tips: bool,
    args: &cli::Cli,
) {
    let get_seq_config = types::GetSequenceInfoConfig::default();
    let mut size_graph = unitig_graph.nodes.len();
    let mut counter = 0;
    loop {
        if let Some(max_attempts) = max_attempts {
            if counter == max_attempts {
                break;
            }
        }
        unitig_graph.remove_tips(tip_length_cutoff, tip_read_cutoff, save_tips, args.c);
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        unitig_graph.pop_bubbles(max_bubble_threshold, Some(max_bubble_tigs), save_tips);
        unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        //unitig_graph.cut_z_edges_circular_only(args);
        //unitig_graph.get_sequence_info(&twin_reads, &get_seq_config);
        if unitig_graph.nodes.len() == size_graph {
            break;
        }
        size_graph = unitig_graph.nodes.len();
        counter += 1;
    }
}

fn progressive_coverage_contigs_circular(
    unitig_graph: unitig::UnitigGraph,
    twin_reads: &Vec<types::TwinRead>,
    args: &cli::Cli,
    temp_dir: &PathBuf,
    _output_dir: &PathBuf,
) -> unitig::UnitigGraph {
    log::info!("Progressive coverage filtering...");
    let prog_dir = temp_dir.join("progressive");
    let max_cov = unitig_graph
        .nodes
        .values()
        .map(|x| x.min_read_depth_multi.unwrap().iter().sum::<f64>() / ID_THRESHOLD_ITERS as f64)
        .max_by(|x, y| x.partial_cmp(y).unwrap())
        .unwrap_or(1.);
    let max_cov = max_cov.min(1000.);

    let tip_length_cutoff_heavy = args.tip_length_cutoff * 30;
    let tip_read_cutoff_heavy = args.tip_read_cutoff * 30;
    let bubble_threshold_heavy = 2_500_000;

    let mut cov_to_graph_map = FxHashMap::default();
    let mut unitig_graph_with_threshold = unitig_graph.clone();

    let up_to_30 = (0..30).collect::<Vec<_>>();
    let after_30 = (30..=max_cov as usize).step_by(2).collect::<Vec<_>>();
    let all_covs = up_to_30.iter().chain(after_30.iter());

    for &cov_thresh in all_covs.into_iter() {
        let cov_thresh = cov_thresh as f64;

        unitig_graph_with_threshold.cut_coverage(cov_thresh);
        unitig_graph_with_threshold
            .get_sequence_info(&twin_reads, &types::GetSequenceInfoConfig::default());

        unitig_graph_with_threshold.cut_z_edges(args);
        unitig_graph_with_threshold
            .get_sequence_info(&twin_reads, &types::GetSequenceInfoConfig::default());

        remove_tips_until_stable(
            &mut unitig_graph_with_threshold,
            twin_reads,
            tip_length_cutoff_heavy,
            tip_read_cutoff_heavy,
            bubble_threshold_heavy,
            MAX_BUBBLE_UNITIGS_FINAL_STAGE,
            None,
            &temp_dir,
            true,
            &args,
        );

        unitig_graph_with_threshold
            .get_sequence_info(&twin_reads, &types::GetSequenceInfoConfig::default());

        if cov_thresh < 10. {
            let prog_dir_cov = prog_dir.join(format!("cov_{}", cov_thresh));
            std::fs::create_dir_all(&prog_dir_cov).unwrap();
            unitig_graph_with_threshold.to_gfa(
                prog_dir_cov.join("filtered_graph.gfa"),
                true,
                true,
                &twin_reads,
                &args,
            );
        }

        // Push contigs at this coverage level
        cov_to_graph_map.insert(cov_thresh as usize, unitig_graph_with_threshold.clone());
    }

    // Includes end and beginning node.
    let mut unitig_graph =
        get_contigs_from_progressive_coverage_circular(unitig_graph, cov_to_graph_map);
    //get_contigs_from_progressive_coverage_old(cov_to_graph_map, &args, &temp_dir);
    unitig_graph.get_sequence_info(&twin_reads, &types::GetSequenceInfoConfig::default());

    return unitig_graph;
}
