///|
fn close(a : Double, b : Double) -> Bool {
  let d = a - b
  (if d < 0.0 { -d } else { d }) < 0.000001
}

///|
fn spec(
  title : String,
  precursor : Double,
  peaks : Array[(Double, Double)],
) -> @moonspec.Spectrum {
  @moonspec.Spectrum::new(
    title,
    precursor,
    1,
    peaks.map(fn(p) { @moonspec.Peak::new(p.0, p.1) }),
  )
}

///|
test "parse_mgf reads title, precursor, charge and peaks" {
  let text =
    #|BEGIN IONS
    #|TITLE=compound A
    #|PEPMASS=500.25 12345
    #|CHARGE=2+
    #|100.0 1000
    #|200.5 500
    #|END IONS
    #|
    #|BEGIN IONS
    #|TITLE=compound B
    #|PEPMASS=300.0
    #|CHARGE=1+
    #|150.0 800
    #|END IONS
    #|
  match @moonspec.parse_mgf(text) {
    Ok(spectra) => {
      assert_eq(spectra.length(), 2)
      assert_eq(spectra[0].title(), "compound A")
      assert_true(close(spectra[0].precursor_mz(), 500.25))
      assert_eq(spectra[0].charge(), 2)
      assert_eq(spectra[0].peaks().length(), 2)
      assert_true(close(spectra[0].peaks()[1].mz(), 200.5))
      assert_eq(spectra[1].title(), "compound B")
    }
    Err(e) => assert_true(false, msg=e)
  }
}

///|
test "parse_mgf reports errors instead of crashing" {
  match @moonspec.parse_mgf("BEGIN IONS\n100.0 10\n") {
    Ok(_) => assert_true(false, msg="missing END IONS should fail")
    Err(_) => ()
  }
  match @moonspec.parse_mgf("BEGIN IONS\nabc def\nEND IONS\n") {
    Ok(_) => assert_true(false, msg="malformed peak should fail")
    Err(_) => ()
  }
}

///|
test "preprocess filters, transforms and keeps top_n" {
  // Base peak 100, threshold 5% = 5, so intensity 1 is dropped.
  // sqrt transform: 100 -> 10, 25 -> 5.
  let s = spec("q", 500.0, [(200.0, 25.0), (100.0, 100.0), (300.0, 1.0)])
  let p = @moonspec.preprocess(s, min_relative_intensity=0.05)
  assert_eq(p.peaks().length(), 2)
  assert_true(close(p.peaks()[0].mz(), 100.0))
  assert_true(close(p.peaks()[0].intensity(), 10.0))
  assert_true(close(p.peaks()[1].intensity(), 5.0))
  let top1 = @moonspec.preprocess(s, min_relative_intensity=0.0, top_n=1)
  assert_eq(top1.peaks().length(), 1)
  assert_true(close(top1.peaks()[0].mz(), 100.0))
}

///|
test "cosine similarity hand-computed examples" {
  // a = (3, 4), b = (4, 3): dot = 24, norms 5 and 5, cosine = 0.96.
  let a = spec("a", 500.0, [(100.0, 3.0), (200.0, 4.0)])
  let b = spec("b", 500.0, [(100.0, 4.0), (200.0, 3.0)])
  assert_true(close(@moonspec.cosine_similarity(a, b), 0.96))
  assert_true(close(@moonspec.cosine_similarity(a, a), 1.0))
  // No shared m/z within tolerance: orthogonal.
  let c = spec("c", 500.0, [(150.0, 1.0), (250.0, 1.0)])
  assert_true(close(@moonspec.cosine_similarity(a, c), 0.0))
  // m/z offset 0.01 is inside the default 0.02 tolerance.
  let d = spec("d", 500.0, [(100.01, 3.0), (200.01, 4.0)])
  assert_true(close(@moonspec.cosine_similarity(a, d), 1.0))
}

///|
test "modified cosine accounts for precursor shift" {
  // b is a shifted by +14 Da in both precursor and fragments.
  let a = spec("a", 500.0, [(100.0, 1.0), (200.0, 1.0)])
  let b = spec("b", 514.0, [(114.0, 1.0), (214.0, 1.0)])
  assert_true(close(@moonspec.cosine_similarity(a, b), 0.0))
  assert_true(close(@moonspec.modified_cosine_similarity(a, b), 1.0))
}

///|
test "spectral entropy and entropy similarity" {
  // One peak: entropy 0. Two equal peaks: entropy ln(2) = 0.693147...
  let one = spec("one", 500.0, [(100.0, 5.0)])
  assert_true(close(@moonspec.spectral_entropy(one), 0.0))
  let two = spec("two", 500.0, [(100.0, 1.0), (200.0, 1.0)])
  assert_true(close(@moonspec.spectral_entropy(two), 0.6931471805599453))
  assert_true(close(@moonspec.spectral_entropy_similarity(two, two), 1.0))
  let disjoint = spec("x", 500.0, [(150.0, 1.0), (250.0, 1.0)])
  assert_true(close(@moonspec.spectral_entropy_similarity(two, disjoint), 0.0))
}

///|
test "search_library filters by precursor and ranks by score" {
  let query = spec("q", 500.0, [(100.0, 3.0), (200.0, 4.0)])
  let library = [
    spec("far precursor", 900.0, [(100.0, 3.0), (200.0, 4.0)]),
    spec("close match", 500.1, [(100.0, 4.0), (200.0, 3.0)]),
    spec("exact match", 500.0, [(100.0, 3.0), (200.0, 4.0)]),
    spec("weak match", 499.9, [(100.0, 1.0), (300.0, 1.0)]),
  ]
  let hits = @moonspec.search_library(query, library, top_k=2)
  assert_eq(hits.length(), 2)
  assert_eq(hits[0].title(), "exact match")
  assert_true(close(hits[0].score(), 1.0))
  assert_eq(hits[1].title(), "close match")
  assert_true(close(hits[1].score(), 0.96))
}

///|
test "parse_msp reads NIST-style records" {
  let text =
    #|Name: compound A
    #|PrecursorMZ: 500.25
    #|Precursor_type: [M+2H]2+
    #|Charge: 2
    #|Num Peaks: 3
    #|100.05 900
    #|200.15 1600; 300.25 625
    #|
    #|Name: compound B
    #|PrecursorMZ: 300.0
    #|Num Peaks: 1
    #|150.0 800 "b1 ion"
    #|
  match @moonspec.parse_msp(text) {
    Ok(spectra) => {
      assert_eq(spectra.length(), 2)
      assert_eq(spectra[0].title(), "compound A")
      assert_true(close(spectra[0].precursor_mz(), 500.25))
      assert_eq(spectra[0].charge(), 2)
      assert_eq(spectra[0].peaks().length(), 3)
      assert_true(close(spectra[0].peaks()[2].mz(), 300.25))
      assert_eq(spectra[1].title(), "compound B")
      assert_eq(spectra[1].peaks().length(), 1)
    }
    Err(e) => assert_true(false, msg=e)
  }
}

///|
test "parse_msp reports errors instead of crashing" {
  // Declared peak count does not match the peaks present.
  match @moonspec.parse_msp("Name: x\nNum Peaks: 2\n100.0 10\n") {
    Ok(_) => assert_true(false, msg="Num Peaks mismatch should fail")
    Err(_) => ()
  }
  match @moonspec.parse_msp("Name: x\nPrecursorMZ: abc\n100.0 10\n") {
    Ok(_) => assert_true(false, msg="invalid PrecursorMZ should fail")
    Err(_) => ()
  }
  match @moonspec.parse_msp("100.0 10\n") {
    Ok(_) => assert_true(false, msg="peak before header should fail")
    Err(_) => ()
  }
}
