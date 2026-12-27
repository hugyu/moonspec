///|
/// MoonSpec CLI demo.
///
/// Usage:
///   moon run cmd/main -- compare <a> <b>
///   moon run cmd/main -- search <query> <library> [top_k]
///   moon run cmd/main -- batch <queries> <library> [top_k]
///   moon run cmd/main -- entropy <file>
///   moon run cmd/main -- --help
///   moon run cmd/main            (embedded demo)
///
/// Input files may be MGF, MSP, or mzML; the format is chosen by extension.

///|
async fn read_or_exit(path : String) -> String {
  @fs.read_text(path) catch {
    _ => {
      println("error: cannot read file: \{path}")
      @env.exit(1)
    }
  }
}

///|
fn has_suffix(s : String, suffix : String) -> Bool {
  let a = s.to_array()
  let b = suffix.to_array()
  if b.length() > a.length() {
    return false
  }
  for i in 0..<b.length() {
    if a[a.length() - b.length() + i] != b[i] {
      return false
    }
  }
  true
}

///|
fn parse_or_exit(text : String, path : String) -> Array[@moonspec.Spectrum] {
  let parsed = if has_suffix(path, ".msp") || has_suffix(path, ".MSP") {
    @moonspec.parse_msp(text)
  } else if has_suffix(path, ".mzML") ||
    has_suffix(path, ".mzml") ||
    has_suffix(path, ".MZML") {
    @moonspec.parse_mzml(text)
  } else {
    @moonspec.parse_mgf(text)
  }
  match parsed {
    Ok(spectra) => spectra
    Err(e) => {
      println("error: failed to parse \{path}: \{e}")
      @env.exit(1)
    }
  }
}

///|
fn prepared(spec : @moonspec.Spectrum) -> @moonspec.Spectrum {
  @moonspec.preprocess(spec)
}

///|
fn print_compare(a : @moonspec.Spectrum, b : @moonspec.Spectrum) -> Unit {
  let pa = prepared(a)
  let pb = prepared(b)
  println(
    "A: \{a.title()} (precursor \{a.precursor_mz()}, \{a.peaks().length()} peaks)",
  )
  println(
    "B: \{b.title()} (precursor \{b.precursor_mz()}, \{b.peaks().length()} peaks)",
  )
  println(
    "cosine similarity:            \{@moonspec.cosine_similarity(pa, pb)}",
  )
  println(
    "modified cosine similarity:   \{@moonspec.modified_cosine_similarity(pa, pb)}",
  )
  println(
    "spectral entropy similarity:  \{@moonspec.spectral_entropy_similarity(pa, pb)}",
  )
}

///|
fn print_search(
  query : @moonspec.Spectrum,
  index : @moonspec.SpectralIndex,
  top_k : Int32,
) -> Unit {
  let pq = prepared(query)
  let hits = index.search(pq, top_k~)
  println("query: \{query.title()} (precursor \{query.precursor_mz()})")
  println("library size: \{index.size()}, showing top \{hits.length()}")
  for i in 0..<hits.length() {
    let h = hits[i]
    println(
      "\{i + 1}. score=\{h.score()} precursor=\{h.precursor_mz()} title=\{h.title()}",
    )
  }
}

///|
fn print_usage() -> Unit {
  println("MoonSpec CLI demo")
  println("  compare <a> <b>                  similarity between two spectra")
  println("  search <query> <library> [top_k] Top-K library search (indexed)")
  println("  batch <queries> <library> [top_k]")
  println("                                   search every query in a file")
  println(
    "  entropy <file>                   spectral entropy of each spectrum",
  )
  println("  --help                           this help")
  println("  (no arguments)                   embedded demo")
  println("Input files may be MGF, MSP, or mzML (chosen by extension).")
}

///|
fn print_entropy(spectra : Array[@moonspec.Spectrum]) -> Unit {
  for spec in spectra {
    println(
      "entropy=\{@moonspec.spectral_entropy(spec)} peaks=\{spec.peaks().length()} precursor=\{spec.precursor_mz()} title=\{spec.title()}",
    )
  }
}

///|
async fn main {
  let args = @env.args()
  // args[0] is the program name.
  if args.length() >= 2 &&
    (args[1] == "--help" || args[1] == "-h" || args[1] == "help") {
    print_usage()
  } else if args.length() >= 3 && args[1] == "entropy" {
    let spectra = parse_or_exit(read_or_exit(args[2]), args[2])
    print_entropy(spectra)
  } else if args.length() >= 4 && args[1] == "batch" {
    let queries = parse_or_exit(read_or_exit(args[2]), args[2])
    let library = parse_or_exit(read_or_exit(args[3]), args[3])
    let mut top_k = 3
    if args.length() >= 5 {
      top_k = @string.parse_int(args[4], radix=10) catch {
        _ => {
          println("error: invalid top_k: \{args[4]}")
          @env.exit(1)
        }
      }
    }
    let index = @moonspec.build_index(library.map(prepared))
    for i in 0..<queries.length() {
      if i > 0 {
        println("")
      }
      print_search(queries[i], index, top_k)
    }
  } else if args.length() >= 4 && args[1] == "compare" {
    let a = parse_or_exit(read_or_exit(args[2]), args[2])
    let b = parse_or_exit(read_or_exit(args[3]), args[3])
    if a.length() == 0 || b.length() == 0 {
      println("error: both files must contain at least one spectrum")
      @env.exit(1)
    }
    print_compare(a[0], b[0])
  } else if args.length() >= 4 && args[1] == "search" {
    let query = parse_or_exit(read_or_exit(args[2]), args[2])
    let library = parse_or_exit(read_or_exit(args[3]), args[3])
    if query.length() == 0 {
      println("error: query file contains no spectrum")
      @env.exit(1)
    }
    let mut top_k = 10
    if args.length() >= 5 {
      top_k = @string.parse_int(args[4], radix=10) catch {
        _ => {
          println("error: invalid top_k: \{args[4]}")
          @env.exit(1)
        }
      }
    }
    print_search(query[0], @moonspec.build_index(library.map(prepared)), top_k)
  } else if args.length() <= 1 {
    let query_text =
      #|BEGIN IONS
      #|TITLE=demo query
      #|PEPMASS=500.25
      #|CHARGE=2+
      #|100.05 900
      #|150.10 400
      #|200.15 1600
      #|300.25 625
      #|END IONS
      #|
    let library_text =
      #|BEGIN IONS
      #|TITLE=demo exact-ish match
      #|PEPMASS=500.25
      #|CHARGE=2+
      #|100.05 850
      #|150.10 420
      #|200.15 1500
      #|300.25 600
      #|END IONS
      #|
      #|BEGIN IONS
      #|TITLE=demo unrelated
      #|PEPMASS=500.30
      #|CHARGE=1+
      #|120.00 1000
      #|220.00 1000
      #|320.00 1000
      #|END IONS
      #|
    let query = parse_or_exit(query_text, "<embedded query>")
    let library = parse_or_exit(library_text, "<embedded library>")
    print_compare(query[0], library[0])
    println("")
    print_search(query[0], @moonspec.build_index(library.map(prepared)), 10)
  } else {
    print_usage()
    @env.exit(1)
  }
}
