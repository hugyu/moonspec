///|
priv struct DeflateReader {
  bytes : Bytes
  end : Int32
  mut offset : Int32
  mut bit : Int32
}

///|
// Non-Huffman fields are packed least-significant bit first (RFC 1951).
fn DeflateReader::read(
  self : DeflateReader,
  count : Int32,
) -> Int32 raise MzmlError {
  let mut value = 0
  for i in 0..<count {
    guard self.offset < self.end else {
      raise MzmlError("truncated DEFLATE stream")
    }
    value = value | (((self.bytes[self.offset].to_int() >> self.bit) & 1) << i)
    self.bit += 1
    if self.bit == 8 {
      self.offset += 1
      self.bit = 0
    }
  }
  value
}

///|
fn DeflateReader::align(self : DeflateReader) -> Unit {
  if self.bit != 0 {
    self.offset += 1
    self.bit = 0
  }
}

///|
priv struct DeflateTree {
  counts : Array[Int32]
  symbols : Array[Int32]
  max_bits : Int32
}

///|
fn deflate_tree(
  lengths : ArrayView[Int32],
  code_lengths~ : Bool = false,
) -> DeflateTree raise MzmlError {
  let counts = Array::make(16, 0)
  let mut max_bits = 0
  for length in lengths {
    if length != 0 {
      counts[length] += 1
      if length > max_bits {
        max_bits = length
      }
    }
  }
  let offsets = Array::make(16, 0)
  let mut available = 1
  for length in 1..<=max_bits {
    available = available * 2 - counts[length]
    guard available >= 0 else { raise MzmlError("oversubscribed DEFLATE tree") }
    offsets[length] = offsets[length - 1] + counts[length - 1]
  }
  guard available == 0 || (!code_lengths && max_bits <= 1) else {
    raise MzmlError("incomplete DEFLATE tree")
  }
  let symbols = Array::make(lengths.length() - lengths.count_if(x => x == 0), 0)
  for symbol, length in lengths {
    if length != 0 {
      symbols[offsets[length]] = symbol
      offsets[length] += 1
    }
  }
  { counts, symbols, max_bits, }
}

///|
// Huffman codes themselves arrive most-significant bit first. Symbols of
// each length have consecutive canonical codes and are stored in code order.
fn DeflateReader::symbol(
  self : DeflateReader,
  tree : DeflateTree,
) -> Int32 raise MzmlError {
  let mut code = 0
  let mut first = 0
  let mut offset = 0
  for length in 1..<=tree.max_bits {
    code = (code << 1) | self.read(1)
    let count = tree.counts[length]
    if code < first + count {
      return tree.symbols[offset + code - first]
    }
    first = (first + count) << 1
    offset += count
  }
  raise MzmlError("invalid DEFLATE Huffman code")
}

///|
fn fixed_deflate_trees() -> (DeflateTree, DeflateTree) raise MzmlError {
  let literals = Array::makei(288, i => {
    if i < 144 {
      8
    } else if i < 256 {
      9
    } else if i < 280 {
      7
    } else {
      8
    }
  })
  (deflate_tree(literals[:]), deflate_tree(Array::make(32, 5)[:]))
}

///|
fn DeflateReader::dynamic_trees(
  self : DeflateReader,
) -> (DeflateTree, DeflateTree) raise MzmlError {
  let literal_count = self.read(5) + 257
  let distance_count = self.read(5) + 1
  let code_count = self.read(4) + 4
  guard literal_count <= 286 else {
    raise MzmlError("invalid DEFLATE tree sizes")
  }
  let order = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15]
  let codes = Array::make(19, 0)
  for i in 0..<code_count {
    codes[order[i]] = self.read(3)
  }
  let tree = deflate_tree(codes[:], code_lengths=true)
  let total = literal_count + distance_count
  let lengths = []
  while lengths.length() < total {
    let code = self.symbol(tree)
    let (length, repeat) = match code {
      16 => {
        guard lengths.last() is Some(last) else {
          raise MzmlError("DEFLATE repeat has no previous code length")
        }
        (last, self.read(2) + 3)
      }
      17 => (0, self.read(3) + 3)
      18 => (0, self.read(7) + 11)
      _ => (code, 1)
    }
    guard repeat <= total - lengths.length() else {
      raise MzmlError("DEFLATE code length repeat exceeds tree size")
    }
    for _ in 0..<repeat {
      lengths.push(length)
    }
  }
  guard lengths[256] != 0 else {
    raise MzmlError("missing DEFLATE end-of-block code")
  }
  (deflate_tree(lengths[:literal_count]), deflate_tree(lengths[literal_count:]))
}

///|
fn DeflateReader::inflate_block(
  self : DeflateReader,
  output : Array[Byte],
  limit : Int32,
  window : Int32,
  literals : DeflateTree,
  distances : DeflateTree,
) -> Unit raise MzmlError {
  // RFC 1951 length and distance code base values and extra-bit counts.
  let length_base = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67,
    83, 99, 115, 131, 163, 195, 227, 258,
  ]
  let distance_base = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769,
    1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577,
  ]
  while true {
    let symbol = self.symbol(literals)
    if symbol == 256 {
      return
    }
    if symbol < 256 {
      guard output.length() < limit else {
        raise MzmlError("zlib output exceeds array size limit")
      }
      output.push(symbol.to_byte())
      continue
    }
    guard symbol <= 285 else { raise MzmlError("invalid DEFLATE length code") }
    let index = symbol - 257
    let length_bits = if index < 8 || index == 28 { 0 } else { (index - 4) / 4 }
    let length = length_base[index] + self.read(length_bits)
    let distance_code = self.symbol(distances)
    guard distance_code < 30 else {
      raise MzmlError("invalid DEFLATE distance code")
    }
    let distance_bits = if distance_code < 4 {
      0
    } else {
      distance_code / 2 - 1
    }
    let distance = distance_base[distance_code] + self.read(distance_bits)
    guard distance <= output.length() && distance <= window else {
      raise MzmlError("DEFLATE distance exceeds available history")
    }
    guard length <= limit - output.length() else {
      raise MzmlError("zlib output exceeds array size limit")
    }
    for _ in 0..<length {
      output.push(output[output.length() - distance])
    }
  }
}

///|
fn inflate_zlib(bytes : Bytes, limit : Int32) -> Bytes raise MzmlError {
  guard bytes.length() >= 6 else { raise MzmlError("truncated zlib stream") }
  let cmf = bytes[0].to_int()
  let flags = bytes[1].to_int()
  guard (cmf & 15) == 8 && cmf >> 4 <= 7 && ((cmf << 8) | flags) % 31 == 0 else {
    raise MzmlError("invalid zlib header")
  }
  guard (flags & 32) == 0 else {
    raise MzmlError("zlib preset dictionaries are unsupported")
  }
  let window = 1 << ((cmf >> 4) + 8)
  let end = bytes.length() - 4
  let reader = { bytes, end, offset: 2, bit: 0, }
  let output : Array[Byte] = []
  while true {
    let final_block = reader.read(1) == 1
    match reader.read(2) {
      0 => {
        reader.align()
        let length = reader.read(16)
        guard reader.read(16) == (length ^ 65535) else {
          raise MzmlError("invalid DEFLATE stored block length")
        }
        guard length <= limit - output.length() else {
          raise MzmlError("zlib output exceeds array size limit")
        }
        for _ in 0..<length {
          output.push(reader.read(8).to_byte())
        }
      }
      1 => {
        let (literals, distances) = fixed_deflate_trees()
        reader.inflate_block(output, limit, window, literals, distances)
      }
      2 => {
        let (literals, distances) = reader.dynamic_trees()
        reader.inflate_block(output, limit, window, literals, distances)
      }
      _ => raise MzmlError("reserved DEFLATE block type")
    }
    if final_block {
      break
    }
  }
  reader.align()
  guard reader.offset == end else {
    raise MzmlError("trailing data in zlib stream")
  }
  let mut a = 1
  let mut b = 0
  for byte in output {
    a = (a + byte.to_int()) % 65521
    b = (b + a) % 65521
  }
  let mut expected = 0
  for i in end..<bytes.length() {
    expected = (expected << 8) | bytes[i].to_int()
  }
  guard expected == ((b << 16) | a) else {
    raise MzmlError("invalid zlib Adler-32 checksum")
  }
  Bytes::from_array(output)
}
