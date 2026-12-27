///|
fn bench_spectrum(i : Int32) -> @moonspec.Spectrum {
  let base = 100.0 + (i % 100).to_double() * 4.0
  let peaks = Array::makei(32, fn(j) {
    @moonspec.Peak::new(
      base + j.to_double() * 0.08 + (i / 100).to_double() * 0.001,
      (1 + (i + j * 7) % 31).to_double(),
    )
  })
  @moonspec.Spectrum::new("", 500.25, 1, peaks)
}

///|
test "cosine (32 peaks per spectrum)" (b : @bench.T) {
  let query = bench_spectrum(1000)
  let candidate = bench_spectrum(0)
  b.bench(fn() { b.keep(@moonspec.cosine_similarity(query, candidate)) })
}

///|
test "brute-force search (1000 spectra)" (b : @bench.T) {
  let library = Array::makei(1000, bench_spectrum)
  let query = bench_spectrum(1000)
  b.bench(fn() { b.keep(@moonspec.search_library(query, library)) })
}

///|
test "indexed search (1000 spectra)" (b : @bench.T) {
  let library = Array::makei(1000, bench_spectrum)
  let index = @moonspec.build_index(library)
  let query = bench_spectrum(1000)
  b.bench(fn() { b.keep(index.search(query)) })
}
