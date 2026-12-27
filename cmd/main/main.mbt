///|
/// MoonSpec CLI demo.
///
/// Usage:
///   moon run cmd/main -- compare <a.mgf> <b.mgf>
///   moon run cmd/main -- search <query.mgf> <library.mgf> [top_k]
///   moon run cmd/main            (embedded demo)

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
fn parse_or_exit(text : String, path : String) -> Array[@moonspec.Spectrum] {
  match @moonspec.parse_mgf(text) {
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
  library : Array[@moonspec.Spectrum],
  top_k : Int32,
) -> Unit {
  let pq = prepared(query)
  let prepared_library = library.map(prepared)
  let hits = @moonspec.search_library(pq, prepared_library, top_k~)
  println("query: \{query.title()} (precursor \{query.precursor_mz()})")
  println("library size: \{library.length()}, showing top \{hits.length()}")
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
  println("  compare <a.mgf> <b.mgf>          similarity between two spectra")
  println("  search <query.mgf> <library.mgf> [top_k]")
  println("                                   Top-K library search")
  println("  (no arguments)                   embedded demo")
}

///|
async fn main {
  let args = @env.args()
  // args[0] is the program name.
  if args.length() >= 4 && args[1] == "compare" {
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
      match @moonspec.parse_double(args[4]) {
        Some(v) => top_k = v.to_int()
        None => {
          println("error: invalid top_k: \{args[4]}")
          @env.exit(1)
        }
      }
    }
    print_search(query[0], library, top_k)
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
    print_search(query[0], library, 10)
  } else {
    print_usage()
    @env.exit(1)
  }
}
