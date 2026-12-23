//! Same clock as the other engines: read a lower triangle of float32, compute, print the bars.
//! bars FILE THRESHOLD print|quiet MAXDIM MODULUS [cocycles]
use canns_lib::ripser::core::rips_lower;
use canns_lib::ripser::matrix::dense::CompressedDistanceMatrix;
use std::io::Write;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = std::time::Instant::now();
    let mut d: Vec<f32>;
    {
        use std::io::Read;
        let mut f = std::fs::File::open(&a[1]).unwrap();
        let len = f.metadata().unwrap().len() as usize / 4;
        d = vec![0f32; len];
        let bytes = unsafe { std::slice::from_raw_parts_mut(d.as_mut_ptr() as *mut u8, len * 4) };
        f.read_exact(bytes).unwrap();
    }
    let t1 = t.elapsed().as_secs_f64();
    let dist = CompressedDistanceMatrix::<true>::from_distances(d).unwrap();
    let r = rips_lower(dist, a[5].parse().unwrap(), a[4].parse().unwrap(), a[2].parse().unwrap(), a.get(6).is_some(), false, false, None, 1.0).unwrap();
    let t2 = t.elapsed().as_secs_f64();
    if a[3] == "print" {
        let o = std::io::stdout();
        let mut o = std::io::BufWriter::new(o.lock());
        for (k, q) in r.births_and_deaths_by_dim.iter().enumerate() {
            for p in q {
                writeln!(o, "{} {} {}", k, p.birth, p.death).unwrap();
            }
        }
    }
    let n: Vec<usize> = r.births_and_deaths_by_dim.iter().map(|q| q.len()).collect();
    let c: usize = r.flat_cocycles_by_dim.iter().flatten().map(|c| c.len()).sum();
    eprintln!("read {:.1} total {:.1} ms bars {:?} cocycle numbers {}", 1e3 * t1, 1e3 * t2, n, c);
}
