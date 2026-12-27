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

///|
test "empty and single-peak spectra behave sanely" {
  let empty = spec("empty", 500.0, [])
  let one = spec("one", 500.0, [(100.0, 5.0)])
  // Similarity against an empty spectrum is 0, never NaN.
  assert_true(close(@moonspec.cosine_similarity(empty, one), 0.0))
  assert_true(close(@moonspec.cosine_similarity(empty, empty), 0.0))
  assert_true(close(@moonspec.modified_cosine_similarity(empty, one), 0.0))
  assert_true(close(@moonspec.spectral_entropy(empty), 0.0))
  assert_true(close(@moonspec.spectral_entropy_similarity(empty, one), 0.0))
  // A single peak compared with itself scores 1.
  assert_true(close(@moonspec.cosine_similarity(one, one), 1.0))
  assert_true(close(@moonspec.spectral_entropy_similarity(one, one), 1.0))
  // Preprocessing and normalization keep empty spectra empty.
  assert_eq(@moonspec.preprocess(empty).peaks().length(), 0)
  assert_eq(@moonspec.l2_normalize(empty).peaks().length(), 0)
  // Zero-intensity peaks are dropped by preprocessing.
  let zeros = spec("zeros", 500.0, [(100.0, 0.0), (200.0, 0.0)])
  assert_eq(@moonspec.preprocess(zeros).peaks().length(), 0)
}

///|
test "tolerance boundary and one-to-one peak matching" {
  let a = spec("a", 500.0, [(100.0, 1.0)])
  // Offset exactly at the tolerance still matches.
  let at_edge = spec("edge", 500.0, [(100.02, 1.0)])
  assert_true(close(@moonspec.cosine_similarity(a, at_edge), 1.0))
  // Offset beyond the tolerance does not match.
  let outside = spec("out", 500.0, [(100.021, 1.0)])
  assert_true(close(@moonspec.cosine_similarity(a, outside), 0.0))
  // A wider tolerance rescues the match.
  assert_true(
    close(@moonspec.cosine_similarity(a, outside, tolerance=0.05), 1.0),
  )
  // Each peak of b is used at most once: two a-peaks near one b-peak
  // can only match it once, so the score stays below 1.
  // a = (1, 1) at 100.0/100.01, b = (1) at 100.005.
  // dot = 1, norms sqrt(2) and 1, cosine = 1/sqrt(2) = 0.7071...
  let dup = spec("dup", 500.0, [(100.0, 1.0), (100.01, 1.0)])
  let single = spec("single", 500.0, [(100.005, 1.0)])
  assert_true(
    close(@moonspec.cosine_similarity(dup, single), 0.7071067811865476),
  )
}

///|
test "search_library edge cases" {
  let query = spec("q", 500.0, [(100.0, 3.0), (200.0, 4.0)])
  // Empty library: no hits.
  assert_eq(@moonspec.search_library(query, []).length(), 0)
  // top_k = 0 returns nothing; top_k larger than the library is fine.
  let library = [spec("only", 500.0, [(100.0, 3.0), (200.0, 4.0)])]
  assert_eq(@moonspec.search_library(query, library, top_k=0).length(), 0)
  assert_eq(@moonspec.search_library(query, library, top_k=99).length(), 1)
  // Negative precursor tolerance disables precursor filtering.
  let far = [spec("far", 900.0, [(100.0, 3.0), (200.0, 4.0)])]
  assert_eq(@moonspec.search_library(query, far).length(), 0)
  let unfiltered = @moonspec.search_library(
    query,
    far,
    precursor_tolerance=-1.0,
  )
  assert_eq(unfiltered.length(), 1)
  assert_true(close(unfiltered[0].score(), 1.0))
  assert_eq(unfiltered[0].index(), 0)
}

///|
test "parse_mgf tolerates unknown headers and CRLF" {
  let text = "BEGIN IONS\r\nTITLE=x\r\nRTINSECONDS=123\r\nPEPMASS=500.0\r\n" +
    "SCANS=42\r\n100.0 10\r\nEND IONS\r\n"
  match @moonspec.parse_mgf(text) {
    Ok(spectra) => {
      assert_eq(spectra.length(), 1)
      assert_eq(spectra[0].title(), "x")
      assert_eq(spectra[0].peaks().length(), 1)
    }
    Err(e) => assert_true(false, msg=e)
  }
  // Empty input parses to zero spectra, not an error.
  match @moonspec.parse_mgf("") {
    Ok(spectra) => assert_eq(spectra.length(), 0)
    Err(e) => assert_true(false, msg=e)
  }
  match @moonspec.parse_msp("") {
    Ok(spectra) => assert_eq(spectra.length(), 0)
    Err(e) => assert_true(false, msg=e)
  }
}

///|
test "merge_peaks clusters nearby peaks with weighted m/z" {
  // (100.00, 1) and (100.01, 3) merge: intensity 4,
  // m/z = (100*1 + 100.01*3) / 4 = 100.0075. (200, 2) stays alone.
  let s = spec("s", 500.0, [(200.0, 2.0), (100.01, 3.0), (100.0, 1.0)])
  let m = @moonspec.merge_peaks(s)
  assert_eq(m.peaks().length(), 2)
  assert_true(close(m.peaks()[0].mz(), 100.0075))
  assert_true(close(m.peaks()[0].intensity(), 4.0))
  assert_true(close(m.peaks()[1].mz(), 200.0))
  // Peaks further apart than the tolerance are untouched.
  let far = spec("far", 500.0, [(100.0, 1.0), (100.05, 1.0)])
  assert_eq(@moonspec.merge_peaks(far).peaks().length(), 2)
  // Empty spectrum stays empty; metadata is preserved.
  let empty = @moonspec.merge_peaks(spec("e", 500.0, []))
  assert_eq(empty.peaks().length(), 0)
  assert_eq(m.title(), "s")
  assert_true(close(m.precursor_mz(), 500.0))
}

///|
test "remove_precursor_peak and filter_mz_range denoise" {
  let s = spec("s", 500.0, [
    (100.0, 1.0),
    (499.8, 9.0),
    (500.4, 8.0),
    (700.0, 1.0),
  ])
  // Default window +-0.5 around precursor 500 drops both artefacts.
  let cleaned = @moonspec.remove_precursor_peak(s)
  assert_eq(cleaned.peaks().length(), 2)
  assert_true(close(cleaned.peaks()[0].mz(), 100.0))
  assert_true(close(cleaned.peaks()[1].mz(), 700.0))
  // No precursor recorded: spectrum returned unchanged.
  let no_prec = spec("np", 0.0, [(100.0, 1.0)])
  assert_eq(@moonspec.remove_precursor_peak(no_prec).peaks().length(), 1)
  // Inclusive m/z range filtering.
  let ranged = @moonspec.filter_mz_range(s, 100.0, 500.4)
  assert_eq(ranged.peaks().length(), 3)
  assert_eq(@moonspec.filter_mz_range(s, 1000.0, 2000.0).peaks().length(), 0)
}

///|
test "inverted index search matches brute-force scores" {
  let query = spec("q", 500.0, [(100.0, 3.0), (200.0, 4.0)])
  let library = [
    spec("exact match", 500.0, [(100.0, 3.0), (200.0, 4.0)]),
    spec("close match", 500.1, [(100.0, 4.0), (200.0, 3.0)]),
    spec("unrelated", 500.0, [(150.0, 1.0), (250.0, 1.0)]),
    spec("far precursor", 900.0, [(100.0, 3.0), (200.0, 4.0)]),
  ]
  let index = @moonspec.build_index(library)
  assert_eq(index.size(), 4)
  let hits = index.search(query)
  // Unrelated shares no fragment bin and far precursor is filtered,
  // so only the two real matches come back, with brute-force scores.
  assert_eq(hits.length(), 2)
  assert_eq(hits[0].title(), "exact match")
  assert_true(close(hits[0].score(), 1.0))
  assert_eq(hits[1].title(), "close match")
  assert_true(close(hits[1].score(), 0.96))
  let brute = @moonspec.search_library(query, library, top_k=2)
  assert_true(close(hits[0].score(), brute[0].score()))
  assert_true(close(hits[1].score(), brute[1].score()))
}

///|
test "inverted index handles bin boundaries and empty library" {
  // Query peak 101.00 and library peak 100.99 fall in different 1 Da
  // bins but within the 0.02 tolerance; neighbour bins must be checked.
  let query = spec("q", 500.0, [(101.0, 1.0)])
  let library = [spec("edge", 500.0, [(100.99, 1.0)])]
  let hits = @moonspec.build_index(library).search(query)
  assert_eq(hits.length(), 1)
  assert_true(close(hits[0].score(), 1.0))
  // Empty library and empty query both return no hits.
  assert_eq(@moonspec.build_index([]).search(query).length(), 0)
  let empty_q = spec("empty", 500.0, [])
  assert_eq(@moonspec.build_index(library).search(empty_q).length(), 0)
}

///|
test "neutral loss spectrum keeps metadata and sorts positive losses" {
  let input = spec("a", 500.0, [
    (100.0, 3.0),
    (500.0, 9.0),
    (510.0, 8.0),
    (200.0, 4.0),
  ])
  let losses = @moonspec.neutral_loss_spectrum(input)
  assert_eq(losses.title(), "a")
  assert_eq(losses.precursor_mz(), 500.0)
  assert_eq(losses.charge(), 1)
  let peaks = losses.peaks()
  assert_eq(peaks.length(), 2)
  assert_eq((peaks[0].mz(), peaks[0].intensity()), (300.0, 4.0))
  assert_eq((peaks[1].mz(), peaks[1].intensity()), (400.0, 3.0))
  assert_eq(input.peaks().length(), 4)
}

///|
test "neutral loss cosine matches shifted fragments by loss" {
  let a = spec("a", 500.0, [(100.0, 3.0), (200.0, 4.0)])
  let b = spec("b", 514.0, [(114.0, 4.0), (214.0, 3.0)])
  // Both loss coordinates match: dot = 24, each norm = 5.
  assert_eq(@moonspec.cosine_similarity(a, b), 0.0)
  assert_true(close(@moonspec.neutral_loss_cosine_similarity(a, b), 0.96))
  let missing = spec("missing precursor", 0.0, [(100.0, 1.0)])
  assert_eq(@moonspec.neutral_loss_cosine_similarity(a, missing), 0.0)
  let offset = spec("offset", 514.125, [(114.0, 4.0), (214.0, 3.0)])
  assert_eq(@moonspec.neutral_loss_cosine_similarity(a, offset), 0.0)
  assert_true(
    close(
      @moonspec.neutral_loss_cosine_similarity(a, offset, tolerance=0.125),
      0.96,
    ),
  )
}

///|
test "greedy clustering checks fixed representatives in input order" {
  let a = spec("a", 500.0, [(100.0, 1.0)])
  let b = spec("b", 600.0, [(100.0, 3.0), (200.0, 4.0)])
  let c = spec("c", 500.0, [(200.0, 1.0)])
  // b scores 3/5 against a and 4/5 against c. The threshold is inclusive.
  let clusters = @moonspec.cluster_spectra([a, b, c], threshold=0.6)
  assert_eq(clusters.length(), 2)
  assert_eq(clusters[0].representative().title(), "a")
  assert_eq(clusters[0].members(), [0, 1])
  assert_eq(clusters[1].representative().title(), "c")
  assert_eq(clusters[1].members(), [2])
  let reordered = @moonspec.cluster_spectra([a, c, b], threshold=0.6)
  assert_eq(reordered[0].members(), [0, 2])
  assert_eq(reordered[1].members(), [1])
  assert_eq(@moonspec.cluster_spectra([]).length(), 0)
  let shifted = spec("shifted", 500.0, [(100.125, 1.0)])
  assert_eq(@moonspec.cluster_spectra([a, shifted]).length(), 2)
  assert_eq(
    @moonspec.cluster_spectra([a, shifted], tolerance=0.125)[0].members(),
    [0, 1],
  )
}

///|
test "spectrum JSON escapes titles and handles non-finite values" {
  let spectrum = spec("谱💡\"\\\n\r\t\u0000\u001F", 500.25, [
    (100.5, 12.5),
    (200.5, 0.0 / 0.0),
  ])
  let expected =
    #|{"title":"谱💡\"\\\n\r\t\u0000\u001f","precursor_mz":500.25,"charge":1,"peaks":[{"mz":100.5,"intensity":12.5},{"mz":200.5,"intensity":null}]}
  assert_eq(@moonspec.spectrum_to_json(spectrum), expected)
  let empty =
    #|{"title":"","precursor_mz":null,"charge":1,"peaks":[]}
  assert_eq(@moonspec.spectrum_to_json(spec("", 1.0 / 0.0, [])), empty)
}

///|
test "search JSON preserves hit order and original library indices" {
  let a = spec("A", 500.25, [(100.5, 1.0)])
  let b = spec("B\"", 500.25, [(200.5, 1.0)])
  let hits = @moonspec.search_library(a, [b, a])
  let expected =
    #|[{"index":1,"title":"A","precursor_mz":500.25,"score":1},{"index":0,"title":"B\"","precursor_mz":500.25,"score":0}]
  assert_eq(@moonspec.search_results_to_json(hits), expected)
  assert_eq(@moonspec.search_results_to_json([]), "[]")
}

///|
test "binary Tanimoto overlap, tolerance, and duplicate positions" {
  let a = @moonspec.Spectrum::new("a", 0.0, 0, [
    @moonspec.Peak::new(200.0, 1.0),
    @moonspec.Peak::new(100.0, 999.0),
    @moonspec.Peak::new(100.0, 3.0),
    @moonspec.Peak::new(300.0, 0.0),
  ])
  let b = @moonspec.Spectrum::new("b", 0.0, 0, [
    @moonspec.Peak::new(100.125, 2.0),
    @moonspec.Peak::new(100.25, 4.0),
    @moonspec.Peak::new(300.0, 5.0),
  ])
  let empty = @moonspec.Spectrum::new("", 0.0, 0, [])
  // Two positions versus three, with one match, gives 1 / (2 + 3 - 1).
  assert_eq(@moonspec.tanimoto_similarity(a, b, tolerance=0.125), 0.25)
  assert_eq(@moonspec.tanimoto_similarity(b, a, tolerance=0.125), 0.25)
  assert_eq(@moonspec.tanimoto_similarity(a, b), 0.0)
  assert_eq(@moonspec.tanimoto_similarity(a, a), 1.0)
  assert_eq(@moonspec.tanimoto_similarity(a, empty), 0.0)
  assert_eq(@moonspec.tanimoto_similarity(empty, empty), 0.0)
}

///|
test "adduct annotation recovers neutral mass in either polarity" {
  for
    (mz, charge, adduct, isotope_index) in [
      (101.00727647, 1, "[M+H]+", 0),
      (122.98922070, 1, "[M+Na]+", 0),
      (138.96315791, 1, "[M+K]+", 0),
      (118.03382555, 1, "[M+NH4]+", 0),
      (98.99272353, -1, "[M-H]-", 0),
      (134.96940126, -1, "[M+Cl]-", 0),
      (51.50895388, 2, "[M+2H]2+", 1),
      (48.99272353, -2, "[M-2H]2-", 0),
    ] {
    let mass = @moonspec.neutral_mass(mz, charge, adduct, isotope_index~).unwrap()
    assert_true((mass - 100.0).abs() < 0.000001)
  }
  assert_eq(@moonspec.neutral_mass(99.0, 1, "[M-H]-"), None)
  assert_eq(@moonspec.neutral_mass(99.0, 0, "[M+H]+"), None)
  assert_eq(@moonspec.neutral_mass(99.0, 1, "unknown"), None)
  assert_eq(@moonspec.neutral_mass(0.5, 1, "[M+H]+"), None)
  assert_eq(@moonspec.neutral_mass(99.0, 1, "[M+H]+", isotope_index=-1), None)
}

///|
test "modified cosine requires two usable precursors for shifts" {
  let b = spec("b", 200.0, [(300.0, 1.0)])
  for precursor in [0.0, -1.0, 0.0 / 0.0, 1.0 / 0.0] {
    let a = spec("a", precursor, [
      (if precursor == -1.0 { 99.0 } else { 100.0 }, 1.0),
    ])
    assert_eq(@moonspec.modified_cosine_similarity(a, b), 0.0)
    assert_eq(@moonspec.modified_cosine_similarity(b, a), 0.0)
    assert_eq(@moonspec.modified_cosine_similarity(a, a), 1.0)
  }
}

///|
test "negative charges survive MGF round trip and MSP parsing" {
  let spectra = @moonspec.parse_mgf("BEGIN IONS\nCHARGE=-2\n100 1\nEND IONS").unwrap()
  assert_eq(spectra[0].charge(), -2)
  assert_eq(
    @moonspec.parse_mgf(@moonspec.write_mgf(spectra)).unwrap()[0].charge(),
    -2,
  )
  assert_eq(
    @moonspec.parse_msp("Name: A\nCharge: 3-\n100 1").unwrap()[0].charge(),
    -3,
  )
}

///|
test "reject malformed and overflowing integer headers" {
  for value in ["1.5", "1x", "1e0", "4294967297"] {
    assert_true(
      @moonspec.parse_msp("Name: A\nNum Peaks: \{value}\n100 1") is Err(_),
    )
    assert_true(
      @moonspec.parse_mgf("BEGIN IONS\nCHARGE=\{value}\nEND IONS") is Err(_),
    )
  }
}

///|
test "GNPS NAME is scoped to each block and TITLE wins in either order" {
  let spectra = @moonspec.parse_mgf(
    "BEGIN IONS\nNAME=A\nEND IONS\nBEGIN IONS\nNAME=B\nTITLE=C\nEND IONS\nBEGIN IONS\nTITLE=D\nNAME=E\nEND IONS",
  ).unwrap()
  assert_eq(spectra.map(s => s.title()), ["A", "C", "D"])
}

///|
test "invalid peaks cannot steal matches or contaminate normalization" {
  let nan = 0.0 / 0.0
  let inf = 1.0 / 0.0
  let a = spec("a", 100.0, [
    (nan, 1000.0),
    (inf, 1000.0),
    (50.0, nan),
    (50.0, -1.0),
    (50.0, inf),
    (50.01, 1.0),
  ])
  let b = spec("b", 100.0, [(50.0, 1.0)])
  assert_eq(@moonspec.preprocess(a).peaks().length(), 1)
  assert_eq(@moonspec.l2_normalize(a).peaks().length(), 1)
  assert_eq(@moonspec.cosine_similarity(b, a), 1.0)
  assert_eq(@moonspec.spectral_entropy_similarity(b, a), 1.0)
}

///|
test "huge intensities preserve cosine, entropy and unit norm" {
  let a = spec("a", 100.0, [(10.0, 1.0e308), (20.0, 1.0e308), (30.0, 1.0e-300)])
  let b = spec("b", 100.0, [(10.0, 1.0), (20.0, 1.0)])
  assert_true(
    close(@moonspec.l2_normalize(a).peaks()[0].intensity(), 0.70710678),
  )
  assert_true(close(@moonspec.cosine_similarity(a, b), 1.0))
  assert_true(close(@moonspec.spectral_entropy(a), 0.69314718))
  assert_true(close(@moonspec.spectral_entropy_similarity(a, b), 1.0))
}

///|
test "detailed modified cosine reports original peaks and two coverage fractions" {
  let a = spec("q", 300.0, [(150.0, 6.0), (100.0, 2.0), (200.0, 2.0)])
  let b = spec("r", 314.0, [(100.0, 1.0), (164.0, 3.0), (250.0, 4.0)])
  let d = @moonspec.score_detailed(a, b, modified=true)
  assert_eq(d.score, @moonspec.modified_cosine_similarity(a, b))
  assert_eq(d.matched_count, 2)
  assert_true(d.pairs[0].match_type == Shifted)
  assert_true(d.pairs[1].match_type == Direct)
  let p = d.pairs[0]
  assert_eq(
    (p.query_mz, p.reference_mz, p.query_intensity, p.reference_intensity),
    (150.0, 164.0, 6.0, 3.0),
  )
  assert_true(close(d.query_coverage, 0.8))
  assert_true(close(d.reference_coverage, 0.5))
  let rev = @moonspec.score_detailed(b, a, modified=true, symmetric=true)
  assert_eq(rev.score, d.score)
  assert_true(rev.pairs[0].match_type == Shifted)
  assert_eq(rev.reference_coverage, d.query_coverage)
}

///|
test "canonical matching resolves competition identically in either direction" {
  let a = spec("", 1.0, [(100.01, 10.0), (100.0, 1.0)])
  let b = spec("", 1.0, [(100.0, 2.0)])
  assert_true(
    @moonspec.cosine_similarity(a, b) != @moonspec.cosine_similarity(b, a),
  )
  let x = @moonspec.score_detailed(a, b, symmetric=true)
  let y = @moonspec.score_detailed(b, a, symmetric=true)
  assert_eq(x.matched_count, 1)
  assert_eq(x.score, y.score)
  assert_eq(x.pairs[0].query_index, y.pairs[0].reference_index)
  assert_eq(x.query_coverage, y.reference_coverage)
  let empty = @moonspec.score_detailed(a, spec("", 0.0, []))
  assert_eq(
    (empty.score, empty.reference_coverage, empty.matched_count),
    (0.0, 0.0, 0),
  )
}

///|
test "bounded heap keeps best scores and earlier indices on ties" {
  let q = spec("", 1.0, [(2.0, 1.0)])
  let lib = [spec("", 1.0, [(2.0, 1.0), (1.0, 1.0)]), q, q, q]
  let idx = @moonspec.build_index(lib)
  for k in [0, 1, 2, -1] {
    let expected = match k {
      0 => []
      1 => [1]
      2 => [1, 2]
      _ => [1, 2, 3, 0]
    }
    assert_eq(
      @moonspec.search_library(q, lib, top_k=k).map(h => h.index()),
      expected,
    )
    assert_eq(idx.search(q, top_k=k).map(h => h.index()), expected)
  }
}
