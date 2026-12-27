///|
fn report(
  label : String,
  library : Array[@moonspec.Spectrum],
  compounds : Array[String],
  search : (@moonspec.Spectrum) -> Array[@moonspec.SearchHit],
) -> Unit {
  // Warm up both search paths before measuring full passes.
  for query in library {
    ignore(search(query))
  }
  let rounds = 5
  let start = @bench.monotonic_clock_start()
  let passes = Array::makei(rounds, _ => library.map(search))
  let elapsed = @bench.monotonic_clock_end(start)
  let mut score = 0.0
  let mut self_hits = 0
  let mut compound_hits = 0
  let mut hit_count = 0
  for i, hits in passes[0] {
    if hits is [hit, ..] {
      hit_count += 1
      score += hit.score()
      if hit.index() == i {
        self_hits += 1
      }
      if hit.index() == i ||
        (compounds[i] != "" && compounds[hit.index()] == compounds[i]) {
        compound_hits += 1
      }
    }
  }
  let count = library.length().to_double()
  let mean_score = if hit_count == 0 {
    0.0
  } else {
    score / hit_count.to_double()
  }
  println(
    "\{label}: hits=\{hit_count}/\{library.length()} mean_top1_cosine=\{mean_score}",
  )
  println(
    "  exact_record_accuracy=\{self_hits.to_double() / count} same_compound_or_self_accuracy=\{compound_hits.to_double() / count}",
  )
  println("  mean_batch_us=\{elapsed / rounds.to_double()} (\{rounds} passes)")
}

///|
fn split_records(input : String, is_mgf : Bool) -> Array[String] {
  let records = []
  let mut record = StringBuilder()
  for line in input.split("\n") {
    let trimmed = line.trim()
    if is_mgf {
      if trimmed == "BEGIN IONS" && !record.is_empty() {
        records.push(record.to_string())
        record = StringBuilder()
      }
      if record.is_empty() && trimmed != "BEGIN IONS" && trimmed != "END IONS" {
        continue
      }
      record.write_string(line.to_owned())
      record.write_char('\n')
      if trimmed != "END IONS" {
        continue
      }
    } else if !trimmed.is_empty() {
      record.write_string(line.to_owned())
      record.write_char('\n')
      continue
    }
    if !record.is_empty() {
      records.push(record.to_string())
      record = StringBuilder()
    }
  }
  if !record.is_empty() {
    records.push(record.to_string())
  }
  records
}

///|
fn mgf_compound(record : String) -> String {
  for line in record.split("\n") {
    if line.trim().strip_prefix("NAME=") is Some(name) {
      return name.trim().to_owned()
    }
  }
  ""
}

///|
async fn main {
  let args = @env.args()
  if args.length() != 2 {
    println(
      "Usage: moon run --target native --release validation/runner -- <file.mgf|file.msp>",
    )
    @env.exit(2)
  }
  let path = args[1]
  let extension = path.to_lower()
  let is_mgf = extension.has_suffix(".mgf")
  if !is_mgf && !extension.has_suffix(".msp") {
    println("Unsupported file extension for \{path}. Expected .mgf or .msp.")
    @env.exit(2)
  }
  let input = @fs.read_text(path) catch {
    _ => {
      println("Cannot read \{path}")
      @env.exit(1)
    }
  }
  let library : Array[@moonspec.Spectrum] = []
  let compounds : Array[String] = []
  let records = split_records(input, is_mgf)
  let total = records.length()
  let mut parsed = 0
  for i, record in records {
    let result = if is_mgf {
      @moonspec.parse_mgf(record)
    } else {
      @moonspec.parse_msp(record)
    }
    match result {
      Ok([spectrum]) => {
        parsed += 1
        if spectrum.precursor_mz() > 0.0 &&
          spectrum.peaks().any(peak => peak.intensity() > 0.0) {
          library.push(spectrum)
          compounds.push(
            if is_mgf {
              mgf_compound(record)
            } else {
              spectrum.title()
            },
          )
        }
      }
      Ok(_) => println("Record \{i + 1}: expected one spectrum")
      Err(error) => println("Record \{i + 1}: \{error}")
    }
  }
  if total == 0 {
    println("No spectrum records found")
    @env.exit(1)
  }
  println(
    "parsed=\{parsed}/\{total} parse_success_rate=\{parsed.to_double() / total.to_double()} searchable=\{library.length()}",
  )
  if library.is_empty() {
    @env.exit(1)
  }
  let start = @bench.monotonic_clock_start()
  let index = @moonspec.build_index(library)
  let elapsed = @bench.monotonic_clock_end(start)
  println("index_build_us=\{elapsed}")
  report("brute_force", library, compounds, query => {
    @moonspec.search_library(query, library, top_k=1)
  })
  report("indexed", library, compounds, query => index.search(query, top_k=1))
  let (exact, name, loo) = experiment(library, compounds, false)
  let (perturbed, same, excluded) = experiment(library, compounds, true)
  fn change(diff : Int32) -> Double {
    diff.to_double() * 100.0 / library.length().to_double()
  }
  println(
    "change_percentage_points exact=\{change(perturbed-exact)} self_or_name=\{change(same-name)} loo_same_name=\{change(excluded-loo)}",
  )
}

///|
/// Deterministic per-record pseudo-random draws in [0,1).
fn perturb(s : @moonspec.Spectrum, seed : Int32) -> @moonspec.Spectrum {
  let mut state = seed.reinterpret_as_uint()
  fn draw() -> Double {
    state = state * 1664525U + 1013904223U
    (state >> 8).reinterpret_as_int().to_double() / 16777216.0
  }
  let peaks = []
  let raw = s.peaks()
  let mut base = 0.0
  for p in raw {
    base = base.max(p.intensity())
    if draw() >= 0.3 {
      peaks.push(@moonspec.Peak::new(p.mz(), p.intensity() * (0.5 + draw())))
    }
  }
  for _ in 0..<((raw.length() + 4) / 5) {
    peaks.push(
      @moonspec.Peak::new(draw() * s.precursor_mz(), base * 0.2 * draw()),
    )
  }
  @moonspec.Spectrum::new(s.title(), s.precursor_mz(), s.charge(), peaks)
}

///|
fn experiment(
  library : Array[@moonspec.Spectrum],
  names : Array[String],
  noisy : Bool,
) -> (Int32, Int32, Int32) {
  let counts : Map[String, Int32] = Map([])
  for name in names {
    counts[name] = counts.get(name).unwrap_or(0) + 1
  }
  let mut eligible = 0
  let mut correct = 0
  let mut self_or_name = 0
  let mut exact = 0
  let mut returned = 0
  for i, s in library {
    let query = if noisy { perturb(s, i + 1) } else { s }
    let hits = @moonspec.search_library(query, library, top_k=2)
    if hits is [first, ..] {
      if first.index() == i {
        exact += 1
      }
      if first.index() == i ||
        (names[i] != "" && names[first.index()] == names[i]) {
        self_or_name += 1
      }
    }
    if names[i] != "" && counts[names[i]] > 1 {
      eligible += 1
    }
    // With a single excluded record, the first two suffice.
    for hit in hits {
      if hit.index() == i {
        continue
      }
      returned += 1
      if names[i] != "" && names[hit.index()] == names[i] {
        correct += 1
      }
      break
    }
  }
  let n = library.length()
  println(
    "noisy=\{noisy} exact=\{exact}/\{n} self_or_name=\{self_or_name}/\{n} loo_returned=\{returned} loo_same_name=\{correct}/\{n} repeated_names=\{correct}/\{eligible}",
  )
  (exact, self_or_name, correct)
}
