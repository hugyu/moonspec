///|
fn mzml_fixture() -> String {
  (
    // The MS1 payload is deliberately unsupported. The MS2 arrays contain
    // m/z [100.0, 200.5] and intensity [1000.0, 500.0] as little-endian doubles.
    #|<?xml version="1.0"?>
    #|<mzML xmlns="http://psi.hupo.org/ms/mzml"><run><spectrumList count="2">
    #|<!-- <spectrum id="ignore"/> -->
    #|<spectrum id="scan=1"><cvParam accession="MS:1000511" value="1"/>
    #|<binaryDataArray><cvParam accession="MS:1000514"/>
    #|<cvParam accession="MS:1000574"/><binary>ignored</binary></binaryDataArray>
    #|</spectrum>
    #|<spectrum defaultArrayLength='2' id='scan=2 &amp; test'>
    #|  <cvParam value="2" accession="MS:1000511" />
    #|  <precursorList><precursor><selectedIonList><selectedIon>
    #|    <cvParam accession="MS:1000744" value="500.25"/>
    #|    <cvParam accession="MS:1000041" value="2"/>
    #|  </selectedIon></selectedIonList></precursor></precursorList>
    #|  <binaryDataArrayList count="2">
    #|    <binaryDataArray><cvParam accession="MS:1000576"/>
    #|      <cvParam accession="MS:1000515"/><cvParam accession="MS:1000523"/>
    #|      <binary>AAAAAABAj0AAAAAA
    #|        AEB/QA==</binary>
    #|    </binaryDataArray>
    #|    <binaryDataArray><cvParam accession="MS:1000514"/>
    #|      <cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/>
    #|      <binary>AAAAAAAAWUAAAAAAABBpQA==</binary>
    #|    </binaryDataArray>
    #|  </binaryDataArrayList>
    #|</spectrum></spectrumList></run></mzML>
  )
}

///|
test "mzML extracts MS2 metadata and pairs little-endian peak arrays" {
  let spectra = @moonspec.parse_mzml(mzml_fixture()).unwrap()
  assert_eq(spectra.length(), 1)
  let spectrum = spectra[0]
  assert_eq(spectrum.title(), "scan=2 & test")
  assert_eq(spectrum.precursor_mz(), 500.25)
  assert_eq(spectrum.charge(), 2)
  assert_eq(spectrum.peaks().map(fn(p) { (p.mz(), p.intensity()) }), [
    (100.0, 1000.0),
    (200.5, 500.0),
  ])
}

///|
fn compressed_mzml_fixture() -> String {
  // Python zlib level 0 for m/z (stored), default for intensity (fixed).
  mzml_fixture()
  .replace_all(old="MS:1000576", new="MS:1000574")
  .replace_all(
    old="AAAAAAAAWUAAAAAAABBpQA==",
    new="eAEBEADv/wAAAAAAAFlAAAAAAAAQaUAHDAFT",
  )
  .replace_all(
    old="AAAAAABAj0AAAAAA\n        AEB/QA==",
    new="eJxjYAACh34HBjBd7wAADKQCDw==",
  )
}

///|
test "mzML inflates stored and fixed Huffman zlib peak arrays" {
  let spectra = @moonspec.parse_mzml(compressed_mzml_fixture()).unwrap()
  assert_eq(spectra[0].peaks().map(p => (p.mz(), p.intensity())), [
    (100.0, 1000.0),
    (200.5, 500.0),
  ])
}

///|
test "mzML inflates dynamic Huffman zlib peak arrays" {
  // zlib.compress(struct.pack("<16d", *(100 + i / 2 for i in range(16))))
  let data = "eJwtyzERADAIxVCkVMq3ARNSkIIUpCCl116yvClmL9fnoDCxsHFw0YIfhYmFjYMburN9EJk="
  let text = compressed_mzml_fixture()
    .replace_all(old="defaultArrayLength='2'", new="defaultArrayLength='16'")
    .replace_all(old="eAEBEADv/wAAAAAAAFlAAAAAAAAQaUAHDAFT", new=data)
    .replace_all(old="eJxjYAACh34HBjBd7wAADKQCDw==", new=data)
  let spectra = @moonspec.parse_mzml(text).unwrap()
  assert_eq(
    spectra[0].peaks().map(p => (p.mz(), p.intensity())),
    Array::makei(16, i => {
      let value = 100.0 + i.to_double() / 2.0
      (value, value)
    }),
  )
}

///|
test "mzML rejects corrupt zlib payloads and excessive expansion" {
  for
    (old, replacement, expected) in [
      ("DKQCDw==", "DKQCDg==", "Adler-32"),
      ("eJxjYAACh34HBjBd7wAADKQCDw==", "eJwAAAAA", "truncated DEFLATE"),
      (
        "defaultArrayLength='2'", "defaultArrayLength='1'", "output exceeds array size",
      ),
    ] {
    let text = compressed_mzml_fixture().replace_all(old~, new=replacement)
    guard @moonspec.parse_mzml(text) is Err(message) else { fail(expected) }
    assert_true(message.contains(expected), msg=message)
  }
}

///|
test "mzML rejects malformed XML and peak arrays" {
  let text = mzml_fixture()
  for
    (old, replacement, expected) in [
      ("</mzML>", "", "unexpected end"),
      ("AAAAAAAAWUAAAAAAABBpQA==", "!", "invalid base64"),
      ("AAAAAAAAWUAAAAAAABBpQA==", "AA==", "multiple of eight"),
      ("AAAAAAAAWUAAAAAAABBpQA==", "AAAAAAAAWUA=", "different lengths"),
      ("defaultArrayLength='2'", "defaultArrayLength='3'", "defaultArrayLength"),
      ("MS:1000523", "MS:1000519", "64-bit float"),
    ] {
    let malformed = text.replace_all(old~, new=replacement)
    guard @moonspec.parse_mzml(malformed) is Err(message) else {
      fail(expected)
    }
    assert_true(message.contains(expected), msg=message)
  }
}

///|
test "MGF parse-write-parse preserves exact metadata and peaks" {
  let text =
    #|BEGIN IONS
    #|TITLE=first
    #|PEPMASS=500.1234567890123 42
    #|CHARGE=2+ and 3+
    #|223.7 4.321987654321987
    #|123.4567890123456 1e-310
    #|END IONS
    #|BEGIN IONS
    #|END IONS
  let original = @moonspec.parse_mgf(text).unwrap()
  let written = @moonspec.write_mgf(original)
  assert_true(written.contains("CHARGE=2+"))
  let reparsed = @moonspec.parse_mgf(written).unwrap()
  assert_eq(reparsed.length(), original.length())
  for i, before in original {
    let after = reparsed[i]
    assert_eq(after.title(), before.title())
    assert_eq(after.precursor_mz(), before.precursor_mz())
    assert_eq(after.charge(), before.charge())
    assert_eq(
      after.peaks().map(fn(p) { (p.mz(), p.intensity()) }),
      before.peaks().map(fn(p) { (p.mz(), p.intensity()) }),
    )
  }
  assert_eq(@moonspec.write_mgf([]), "")
}

///|
test "mzML reads 32-bit floats" {
  let input = mzml_fixture()
    .replace_all(old="MS:1000523", new="MS:1000521")
    .replace_all(old="AAAAAAAAWUAAAAAAABBpQA==", new="AIDIQgCASEM=")
    .replace_all(old="AAAAAABAj0AAAAAA\n        AEB/QA==", new="AAB6RAAAAD4=")
  let malformed = input.replace_all(old="AIDIQgCASEM=", new="AA==")
  guard @moonspec.parse_mzml(malformed) is Err(message) else {
    fail("accepted incomplete float")
  }
  assert_true(message.contains("multiple of four"))
  let spectra = @moonspec.parse_mzml(input).unwrap()
  assert_eq(spectra[0].peaks().map(p => (p.mz(), p.intensity())), [
    (100.25, 1000.0),
    (200.5, 0.125),
  ])
}

///|
test "mzML reads compressed 32-bit floats" {
  let input = compressed_mzml_fixture()
    .replace_all(old="MS:1000523", new="MS:1000521")
    .replace_all(
      old="eAEBEADv/wAAAAAAAFlAAAAAAAAQaUAHDAFT",
      new="eJxjaDjhxNDg4QwAC9UClg==",
    )
    .replace_all(
      old="eJxjYAACh34HBjBd7wAADKQCDw==",
      new="eJxjYKhyYWBgsAMABHYA/Q==",
    )
  let spectra = @moonspec.parse_mzml(input).unwrap()
  assert_eq(spectra[0].peaks().map(p => (p.mz(), p.intensity())), [
    (100.25, 1000.0),
    (200.5, 0.125),
  ])
}
