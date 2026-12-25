//! The bars of the distance matrices in files.

use asaph::{
    batch, prepare_dense, rips_dense, run_prepared, Batch, DenseDistanceMatrix, Options,
    RipsResults,
};
use std::fs::File;
use std::io::{BufWriter, Read, Seek, Write};
use std::process::ExitCode;
use std::str::FromStr;
use std::time::Instant;

const USAGE: &str = "\
usage: asaph [options] FILE...

Every FILE holds the lower triangle of a distance matrix as little-endian
float32, row by row: (1, 0), (2, 0), (2, 1), (3, 0), ... One line per bar goes
to the standard output: its dimension, birth and death. With several files the
bars of a file follow a line with its name.

  --dim D        highest dimension (1)
  --threshold T  leave out longer edges (the enclosing radius)
  --modulus P    coefficients modulo the prime P, at most 251 (2)
  --cocycles     compute representative cocycles too; only their size is told
  --jobs N       compute N files at the same time (the cores)
  --quiet        do not print the bars
  --verbose      say on stderr what is being done";

struct Request {
    files: Vec<String>,
    options: Options,
    quiet: bool,
    jobs: usize,
}

fn number<T: FromStr>(name: &str, text: Option<String>) -> Result<T, String> {
    let text = text.ok_or(format!("{name} needs a number"))?;
    text.parse()
        .map_err(|_| format!("{name} needs a number, not {text}"))
}

/// None when help is asked for.
fn parse(mut args: impl Iterator<Item = String>) -> Result<Option<Request>, String> {
    let mut options = Options::default();
    let (mut files, mut quiet, mut jobs) = (Vec::new(), false, 0);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--dim" => options.max_dim = number(&arg, args.next())?,
            "--threshold" => options.threshold = number(&arg, args.next())?,
            "--modulus" => options.modulus = number(&arg, args.next())?,
            "--cocycles" => options.cocycles = true,
            "--jobs" => {
                jobs = number(&arg, args.next())?;
                if jobs == 0 {
                    return Err("--jobs needs a number above zero".to_string());
                }
            }
            "--quiet" => quiet = true,
            "--verbose" => options.verbose = true,
            "--help" | "-h" => return Ok(None),
            _ if arg.starts_with("--") => return Err(format!("unknown option {arg}")),
            _ => files.push(arg),
        }
    }
    if files.is_empty() {
        return Err("no file".to_string());
    }
    Ok(Some(Request {
        files,
        options,
        quiet,
        jobs,
    }))
}

/// The lengths of the file `name`. The caller names the file in what it says
/// of a failure.
fn read(name: &str) -> Result<Vec<f32>, String> {
    // The file is the lengths, one little-endian float32 after the other,
    // read into their place (docs/adr/0015).
    let failed = |e: std::io::Error| e.to_string();
    let mut file = File::open(name).map_err(failed)?;
    let metadata = file.metadata().map_err(failed)?;
    if !metadata.is_file() || metadata.len() == 0 {
        // A pipe, a device or a file of the system that does not tell its
        // length: in pieces, so that the matrix is not held twice.
        const PIECE: u64 = 1 << 20;
        let mut lengths = Vec::new();
        let mut piece = Vec::with_capacity(PIECE as usize);
        loop {
            piece.clear();
            let mut part = Read::by_ref(&mut file).take(PIECE);
            part.read_to_end(&mut piece).map_err(failed)?;
            if piece.is_empty() {
                return Ok(lengths);
            }
            if piece.len() % 4 != 0 {
                return Err("not a whole number of float32".to_string());
            }
            let words = piece.chunks_exact(4);
            lengths.extend(words.map(|b| f32::from_le_bytes([b[0], b[1], b[2], b[3]])));
        }
    }
    // On some systems /dev/stdin goes on where the file stands, not at its start.
    let from = file.stream_position().map_err(failed)?;
    let bytes = metadata.len().saturating_sub(from);
    if bytes % 4 != 0 {
        return Err("not a whole number of float32".to_string());
    }
    let count = (bytes / 4) as usize;
    let mut lengths = vec![0.0f32; count];
    // before the file is read into it, while the pages are untouched
    // (docs/adr/0014)
    asaph::huge_pages(&mut lengths);
    // SAFETY: the slice covers the memory of `lengths`, which is `count`
    // float32 long and is not touched while the file is read into it.
    let block =
        unsafe { std::slice::from_raw_parts_mut(lengths.as_mut_ptr().cast::<u8>(), count * 4) };
    // several threads read from the start of the file
    let threads = if from == 0 {
        asaph::read_threads(count)
    } else {
        1
    };
    read_into(&mut file, block, threads).map_err(failed)?;
    #[cfg(target_endian = "big")]
    for d in &mut lengths {
        *d = f32::from_bits(d.to_bits().swap_bytes());
    }
    Ok(lengths)
}

/// The bytes of `file` into `block`, on `threads` threads where the system has
/// `pread`: every thread reads a part of its own. One thread otherwise.
#[cfg(unix)]
fn read_into(file: &mut File, block: &mut [u8], threads: usize) -> std::io::Result<()> {
    if threads < 2 {
        return file.read_exact(block);
    }
    use std::os::unix::fs::FileExt;
    let part = block.len().div_ceil(threads);
    let file = &*file;
    std::thread::scope(|scope| {
        let readers: Vec<_> = block
            .chunks_mut(part)
            .enumerate()
            .map(|(index, bytes)| {
                scope.spawn(move || {
                    let mut done = 0;
                    while done < bytes.len() {
                        let at = (index * part + done) as u64;
                        match file.read_at(&mut bytes[done..], at) {
                            Ok(0) => return Err(std::io::ErrorKind::UnexpectedEof.into()),
                            Ok(n) => done += n,
                            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                            Err(e) => return Err(e),
                        }
                    }
                    Ok(())
                })
            })
            .collect();
        for reader in readers {
            reader
                .join()
                .map_err(|_| std::io::Error::other("a reader panicked"))??;
        }
        Ok(())
    })
}

/// Where there is no `pread`, one thread reads it all.
#[cfg(not(unix))]
fn read_into(file: &mut File, block: &mut [u8], _threads: usize) -> std::io::Result<()> {
    file.read_exact(block)
}

fn print(out: &mut impl Write, results: &RipsResults) -> std::io::Result<()> {
    for (dim, bars) in results.births_and_deaths_by_dim.iter().enumerate() {
        for bar in bars {
            writeln!(out, "{dim} {} {}", bar.birth, bar.death)?;
        }
    }
    Ok(())
}

/// What a computation gave, after its times: the bars by dimension, and the
/// size of the cocycles where they were asked for.
fn summary(results: &RipsResults, cocycles: bool) -> String {
    let bars: Vec<usize> = results
        .births_and_deaths_by_dim
        .iter()
        .map(Vec::len)
        .collect();
    let mut line = format!("bars {bars:?}");
    if cocycles {
        let numbers = results.flat_cocycles_by_dim.iter().flatten();
        let numbers: usize = numbers.map(Vec::len).sum();
        line += &format!(", cocycles {numbers} numbers");
    }
    line
}

/// The bars of one file.
fn run_one(name: &str, options: Options, quiet: bool) -> Result<(), String> {
    let start = Instant::now();
    let since = || start.elapsed().as_secs_f64() * 1e3;
    let at = |e: String| format!("{name}: {e}");
    let dist = DenseDistanceMatrix::from_lower_triangle(read(name).map_err(at)?).map_err(at)?;
    let read_in = since();
    let cocycles = options.cocycles;
    let results = rips_dense(dist, options).map_err(at)?;
    let done = since();
    if !quiet {
        let mut out = BufWriter::new(std::io::stdout().lock());
        print(&mut out, &results)
            .and_then(|()| out.flush())
            .map_err(|e| at(e.to_string()))?;
    }
    eprintln!(
        "read {read_in:.1} ms, total {done:.1} ms, {}",
        summary(&results, cocycles)
    );
    Ok(())
}

/// The options of the command line for one file of a batch: `Options` has no
/// `Clone`, because the report it may carry is a `Box`, and the command line
/// has none.
fn same_options(options: &Options) -> Options {
    let mut own = Options::default();
    own.max_dim = options.max_dim;
    own.threshold = options.threshold;
    own.modulus = options.modulus;
    own.cocycles = options.cocycles;
    own.verbose = options.verbose;
    own
}

/// The bars of every file: the files are read and prepared on all the cores,
/// and the passes over the edges then run, one file on one thread each
/// (docs/adr/0022). A file that fails is told of, the others are computed all
/// the same.
fn run_many(request: Request) -> Result<(), String> {
    let start = Instant::now();
    let Request {
        files,
        options,
        quiet,
        jobs,
    } = request;
    let cocycles = options.cocycles;
    let outcomes = batch(
        files.clone(),
        Batch { workers: jobs },
        |name| {
            let started = Instant::now();
            let dist = DenseDistanceMatrix::from_lower_triangle(read(&name)?)?;
            let read_in = started.elapsed().as_secs_f64() * 1e3;
            let prepared = prepare_dense(dist, same_options(&options))?;
            let prepared_in = started.elapsed().as_secs_f64() * 1e3;
            Ok((name, prepared, read_in, prepared_in))
        },
        |(name, prepared, read_in, prepared_in)| {
            let started = Instant::now();
            let results = run_prepared(prepared);
            let run_in = started.elapsed().as_secs_f64() * 1e3;
            Ok((name, results, read_in, prepared_in, run_in))
        },
    );
    let mut out = BufWriter::new(std::io::stdout().lock());
    let mut failed = 0;
    for (name, outcome) in files.iter().zip(&outcomes) {
        match outcome {
            Ok((_, results, read_in, prepared_in, run_in)) => {
                if !quiet {
                    writeln!(out, "# {name}")
                        .and_then(|()| print(&mut out, results))
                        .map_err(|e| e.to_string())?;
                }
                eprintln!(
                    "{name}: read {read_in:.1} ms, prepared {prepared_in:.1} ms, \
                     run {run_in:.1} ms, {}",
                    summary(results, cocycles)
                );
            }
            Err(e) => {
                failed += 1;
                eprintln!("asaph: {name}: {e}");
            }
        }
    }
    out.flush().map_err(|e| e.to_string())?;
    eprintln!(
        "asaph: {} of {} files in {:.1} ms",
        files.len() - failed,
        files.len(),
        start.elapsed().as_secs_f64() * 1e3
    );
    if failed > 0 {
        return Err(format!("{failed} of {} files failed", files.len()));
    }
    Ok(())
}

fn main() -> ExitCode {
    let request = match parse(std::env::args().skip(1)) {
        Ok(Some(request)) => request,
        Ok(None) => {
            println!("{USAGE}");
            return ExitCode::SUCCESS;
        }
        Err(e) => {
            eprintln!("asaph: {e}\n\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    let outcome = match request.files.as_slice() {
        [file] => run_one(file, request.options, request.quiet),
        _ => run_many(request),
    };
    match outcome {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("asaph: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{run_one, Options};

    #[test]
    fn a_file_that_cannot_be_read_is_named() {
        let name = "no-such-directory/no-such-file.bin";
        let e = run_one(name, Options::default(), true).unwrap_err();
        assert!(e.starts_with("no-such-directory/no-such-file.bin: "), "{e}");
    }
}
