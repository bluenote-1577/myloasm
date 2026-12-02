use assert_cmd::prelude::*;
use std::fs;
use std::path::Path;
use std::process::Command;
use tempfile::TempDir;

/// Run a full assembly into `output_dir`, then re-run with `exist` and the same output
/// dir, asserting both succeed and the final assembly is identical.
fn run_and_checkpoint(
    test_input: &Path,
    extra_args: &[&str],
) -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = TempDir::new()?;
    let output_dir = temp_dir.path().join("output");

    // First run: full assembly
    let mut cmd = Command::cargo_bin("myloasm")?;
    cmd.arg(test_input.to_str().unwrap())
        .arg("-o")
        .arg(output_dir.to_str().unwrap())
        .arg("-t")
        .arg("20");
    for a in extra_args {
        cmd.arg(a);
    }
    cmd.assert().success();

    let first_assembly = fs::read_to_string(output_dir.join("assembly_primary.fa"))?;

    // Second run: resume from checkpoints via "exist"
    let mut cmd2 = Command::cargo_bin("myloasm")?;
    cmd2.arg("exist")
        .arg("-o")
        .arg(output_dir.to_str().unwrap())
        .arg("-t")
        .arg("20");
    for a in extra_args {
        cmd2.arg(a);
    }
    cmd2.assert().success();

    let second_assembly = fs::read_to_string(output_dir.join("assembly_primary.fa"))?;

    assert_eq!(
        first_assembly, second_assembly,
        "Assembly output changed between full run and checkpoint resume"
    );

    Ok(())
}

#[test]
fn test_missing_input() -> Result<(), Box<dyn std::error::Error>> {
    let mut cmd = Command::cargo_bin("myloasm")?;
    cmd.assert().failure();
    Ok(())
}

#[test]
fn test_nanopore_basic_run_2kb_plasmid() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = TempDir::new()?;
    let output_dir = temp_dir.path().join("output");

    let test_input = Path::new("tests/reads/2kb_plas.fq");

    let mut cmd = Command::cargo_bin("myloasm")?;
    cmd.arg(test_input.to_str().unwrap())
        .arg("-o")
        .arg(output_dir.to_str().unwrap())
        .arg("-t")
        .arg("20"); // Use fewer threads for testing

    cmd.assert().success();

    // Check output directory exists and contains expected files
    assert!(output_dir.exists());
    assert!(output_dir.join("assembly_primary.fa").exists());

    //Check the assembly file has > 1.8kb and <2kb and has only one contig
    let assembly_file = output_dir.join("assembly_primary.fa");
    let assembly_content = fs::read_to_string(&assembly_file)?;
    let contigs: Vec<&str> = assembly_content
        .lines()
        .filter(|line| line.starts_with('>'))
        .collect();
    println!("Contigs found: {:?}", contigs);
    assert_eq!(
        contigs.len(),
        1,
        "Expected 1 contig, found {}",
        contigs.len()
    );
    let contig_length = assembly_content
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect::<String>()
        .len();
    assert!(
        contig_length > 1800 && contig_length < 2000,
        "Expected contig length between 1800 and 2000, found {}",
        contig_length
    );

    Ok(())
}

#[test]
fn test_nanopore_basic_run_48kb_plasmid() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = TempDir::new()?;
    let output_dir = temp_dir.path().join("output");

    let test_input = Path::new("tests/reads/40kb_plas.fq");

    let mut cmd = Command::cargo_bin("myloasm")?;
    cmd.arg(test_input.to_str().unwrap())
        .arg("-o")
        .arg(output_dir.to_str().unwrap())
        .arg("-t")
        .arg("20"); // Use fewer threads for testing

    cmd.assert().success();

    // Check output directory exists and contains expected files
    assert!(output_dir.exists());
    assert!(output_dir.join("assembly_primary.fa").exists());

    //Check the assembly file has > 1.8kb and <2kb and has only one contig
    let assembly_file = output_dir.join("assembly_primary.fa");
    let assembly_content = fs::read_to_string(&assembly_file)?;
    let contigs: Vec<&str> = assembly_content
        .lines()
        .filter(|line| line.starts_with('>'))
        .collect();
    println!("Contigs found: {:?}", contigs);
    assert_eq!(
        contigs.len(),
        1,
        "Expected 1 contig, found {}",
        contigs.len()
    );
    let contig_length = assembly_content
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect::<String>()
        .len();
    assert!(
        contig_length > 40000 && contig_length < 60000,
        "Expected contig length between 40000 and 60000, found {}",
        contig_length
    );

    Ok(())
}

// ── Checkpoint / "exist" tests ────────────────────────────────────────────────

/// Full run → exist resume produces identical assembly (2 kb plasmid).
#[test]
fn test_exist_checkpoint_2kb_plasmid() -> Result<(), Box<dyn std::error::Error>> {
    run_and_checkpoint(Path::new("tests/reads/2kb_plas.fq"), &[])
}

/// Full run → exist resume produces identical assembly (48 kb plasmid).
#[test]
fn test_exist_checkpoint_48kb_plasmid() -> Result<(), Box<dyn std::error::Error>> {
    run_and_checkpoint(Path::new("tests/reads/40kb_plas.fq"), &[])
}

/// Verify that passing "exist" without a prior run (no binary_temp) exits with failure.
#[test]
fn test_exist_without_prior_run_fails() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = TempDir::new()?;
    let output_dir = temp_dir.path().join("output");

    let mut cmd = Command::cargo_bin("myloasm")?;
    cmd.arg("exist")
        .arg("-o")
        .arg(output_dir.to_str().unwrap())
        .arg("-t")
        .arg("4");
    cmd.assert().failure();
    Ok(())
}

#[test]
fn test_nanopore_basic_run_48kb_plasmid_fasta() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = TempDir::new()?;
    let output_dir = temp_dir.path().join("output");

    let test_input = Path::new("tests/reads/40kb_plas.fa");

    let mut cmd = Command::cargo_bin("myloasm")?;
    cmd.arg(test_input.to_str().unwrap())
        .arg("-o")
        .arg(output_dir.to_str().unwrap())
        .arg("-t")
        .arg("20"); // Use fewer threads for testing

    cmd.assert().success();

    // Check output directory exists and contains expected files
    assert!(output_dir.exists());
    assert!(output_dir.join("assembly_primary.fa").exists());

    //Check the assembly file has > 1.8kb and <2kb and has only one contig
    let assembly_file = output_dir.join("assembly_primary.fa");
    let assembly_content = fs::read_to_string(&assembly_file)?;
    let contigs: Vec<&str> = assembly_content
        .lines()
        .filter(|line| line.starts_with('>'))
        .collect();
    println!("Contigs found: {:?}", contigs);
    Ok(())
}

/// A single read spanning >= 2 copies of a small plasmid contains every other read of it, so
/// the plasmid used to vanish from the assembly. The concatemer rescue must recover the monomer.
///
/// The reads are simulated from a public 13,841 bp plasmid (CP149490.1): one read spanning it
/// about four times, one about twice, and 48 single-copy reads, with ~1% errors.
#[test]
fn test_concatemer_read_does_not_hide_14kb_plasmid() -> Result<(), Box<dyn std::error::Error>> {
    let test_input = Path::new("tests/reads/14kb_plas_concatemer.fq.gz");

    let run = |extra_args: &[&str]| -> Result<String, Box<dyn std::error::Error>> {
        let temp_dir = TempDir::new()?;
        let output_dir = temp_dir.path().join("output");
        let mut cmd = Command::cargo_bin("myloasm")?;
        cmd.arg(test_input.to_str().unwrap())
            .arg("-o")
            .arg(output_dir.to_str().unwrap())
            .arg("-t")
            .arg("4")
            .args(extra_args);
        cmd.assert().success();
        Ok(fs::read_to_string(output_dir.join("assembly_primary.fa"))?)
    };

    let assembly = run(&[])?;
    let headers: Vec<&str> = assembly.lines().filter(|l| l.starts_with('>')).collect();
    assert_eq!(headers.len(), 1, "Expected 1 contig, found {:?}", headers);
    assert!(
        headers[0].contains("circular-yes"),
        "Expected a circular contig, found {}",
        headers[0]
    );
    let contig_length = assembly
        .lines()
        .filter(|l| !l.starts_with('>'))
        .collect::<String>()
        .len();
    assert!(
        contig_length > 13_700 && contig_length < 13_980,
        "Expected the ~13.8 kb monomer, found {} bp",
        contig_length
    );

    // Documents the failure being fixed: without the rescue nothing is assembled.
    let assembly_without_rescue = run(&["--disable-concatemer-rescue"])?;
    assert!(assembly_without_rescue.lines().all(|l| !l.starts_with('>')));

    Ok(())
}
