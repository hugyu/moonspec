///|
fn report(
  label : String,
  library : Array[@moonspec.Spectrum],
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
        (library[i].title() != "" && hit.title() == library[i].title()) {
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
async fn main {
  let args = @env.args()
  if args.length() != 2 {
    println(
      "Usage: moon run --target native --release validation/runner -- <file.msp>",
    )
    @env.exit(2)
  }
  let input = @fs.read_text(args[1]) catch {
    _ => {
      println("Cannot read \{args[1]}")
      @env.exit(1)
    }
  }
  let library : Array[@moonspec.Spectrum] = []
  let mut total = 0
  let mut parsed = 0
  let mut record = StringBuilder()
  for line in (input + "\n\n").split("\n") {
    if !line.trim().is_empty() {
      record.write_string(line.to_owned())
      record.write_char('\n')
      continue
    }
    if record.is_empty() {
      continue
    }
    total += 1
    match @moonspec.parse_msp(record.to_string()) {
      Ok([spectrum]) => {
        parsed += 1
        if spectrum.precursor_mz() > 0.0 &&
          spectrum.peaks().any(peak => peak.intensity() > 0.0) {
          library.push(spectrum)
        }
      }
      Ok(_) => println("Record \{total}: expected one spectrum")
      Err(error) => println("Record \{total}: \{error}")
    }
    record = StringBuilder()
  }
  if total == 0 {
    println("No MSP records found")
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
  report("brute_force", library, query => {
    @moonspec.search_library(query, library, top_k=1)
  })
  report("indexed", library, query => index.search(query, top_k=1))
}
