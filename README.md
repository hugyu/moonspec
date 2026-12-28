# MoonSpec

MoonBit 串联质谱（MS/MS）谱图相似度与检索库。

小分子串联质谱的谱图相似度计算与谱库检索，是质谱预测、化合物鉴定等研究反复用到的基础能力，但 MoonBit 生态里目前没有对应的库。MoonSpec 把这块补上：解析 MGF / MSP / mzML 格式谱图、导出 MGF，做峰合并、去噪、过滤与强度归一化，计算余弦相似度、修正余弦相似度、谱熵相似度和 Tanimoto 相似度，并支持按前体 m/z 过滤的 Top-K 谱库检索（含倒排索引加速）。纯计算、无第三方服务依赖，clone 下来即可跑测试和演示。

- [mooncakes 已发布版本 v0.8.0](https://mooncakes.io/docs/hugyu/moonspec) · 当前源码 v0.8.0 · `moon test` 41/41 通过。
- [GNPS 自检索验证](validation/RESULTS.md)中，500 条谱图全部解析成功。两种检索方法的 Top-1 原谱命中率均为 98.0%，原谱或同名化合物命中率均为 98.4%。查询谱本身也在库中，这些结果不能用来估计未知样品的鉴定准确率。
- 留一检索排除原谱后，同名 Top-1 命中 117/500（23.4%）；仅统计库中有其他同名记录的查询为 117/203（57.6%）。随机丢峰、改变强度并加入噪声峰后，原谱在库时精确命中率从 98.0% 降至 88.8%，留一同名命中率从 23.4% 变为 23.8%。名称仅用作化合物身份的近似标记。

## 功能

- **MGF 解析**：`BEGIN IONS` / `END IONS` 块，`TITLE=` / `PEPMASS=` / `CHARGE=` 头部与 `mz intensity` 峰行；未知头部忽略，格式错误返回带行号的 `Err`，不崩溃。
- **MSP 解析**：NIST / MassBank 文本格式，`Name:` / `PrecursorMZ:` / `Charge:` / `Num Peaks:` 头部（大小写不敏感），支持一行多个 `;` 分隔的峰对与峰注释，并校验声明峰数。
- **mzML 解析**：提取 MS2 谱图和所选离子的前体 m/z、电荷，读取未压缩或经 zlib 压缩的 Base64 小端 32 / 64 位浮点峰数组。
- **MGF 写出**：将谱图写为 MGF 文本，保留谱图与峰的顺序。
- **谱图预处理**：去低强度峰（相对基峰比例）、Top-N 峰保留、sqrt 强度变换、L2 归一化，参数可配。
- **峰合并与去噪**：容差内相近峰合并（强度求和、m/z 强度加权平均）、去除前体离子残留峰、按 m/z 范围过滤。
- **相似度**：
  - 余弦相似度（m/z 容差峰匹配，贪心最近匹配、每峰只用一次）
  - 修正余弦相似度（modified cosine，额外允许前体质量差平移匹配，适用于类似物/中性丢失）
  - 中性丢失余弦相似度（在前体与碎片的 m/z 差值上匹配）
  - 谱熵相似度（spectral entropy similarity，Li et al. 的合并谱熵公式）
- **聚类**：按余弦阈值贪心分组，返回各组的代表谱图和成员下标。
- **JSON 导出**：将谱图与检索结果序列化为紧凑的 JSON 字符串。
- **检索**：前体 m/z 窗口过滤 + 余弦排序的 Top-K 谱库搜索；倒排索引版只对与查询谱共享碎片 m/z 分桶的候选打分，大库更快（分数与暴力检索一致，零分谱省略）。
- **加合离子与同位素**：根据前体 m/z、有符号电荷和指定加合离子计算中性单同位素质量，可选 ¹³C 同位素校正。
- **CLI 演示**：两谱比较、谱库检索、批量查询、谱熵计算、`--help`、无参数内置演示；输入格式按扩展名自动识别 MGF / MSP / mzML。

## 验证与浏览器演示

- CLI 的 `compare`、`search`、`batch` 和内置演示使用默认预处理（基峰强度的 1% 为阈值，不限峰数，强度开平方）。CLI 的 `entropy`、浏览器演示和 GNPS 验证直接使用解析后的峰。
- 相似度计算忽略 m/z 或强度非有限、强度为负的峰。修正余弦仅在两个前体 m/z 均为有限正数时使用平移匹配。
- [浏览器演示](demo/README.md)使用 MoonBit 编译的 JavaScript 在本地比较两条 MGF 谱图，计算余弦、修正余弦和谱熵相似度。镜像图上方为查询谱，下方为参考谱，按直接匹配、平移匹配和未匹配着色，内置相同谱、结构类似物、无关谱和含噪谱四组示例。

## 安装

需要 MoonBit 工具链（https://www.moonbitlang.com/download/）：

```bash
curl -fsSL https://cli.moonbitlang.com/install/unix.sh | bash
```

作为依赖加入你的模块：

```bash
moon add hugyu/moonspec
```

或直接 clone 本仓库运行演示与测试：

```bash
moon test
moon run cmd/main
moon run cmd/main -- compare examples/query.mgf examples/library.msp
moon run cmd/main -- search examples/query.mgf examples/library.mgf 3
moon run cmd/main -- batch examples/query.mgf examples/library.mgf 2
moon run cmd/main -- entropy examples/query.mgf
moon run cmd/main -- compare examples/library.mzML examples/library.mzML
moon run cmd/main -- --help
```

示例输出（compare，MGF 查询谱 vs MSP 谱库首条）：

```text
A: query compound (precursor 500.25, 5 peaks)
B: library exact-ish match (precursor 500.25, 4 peaks)
cosine similarity:            0.9859553088284161
modified cosine similarity:   0.9859553088284161
spectral entropy similarity:  0.9587249057532976
```

示例输出（search，走倒排索引，零分谱不返回）：

```text
query: query compound (precursor 500.25)
library size: 4, showing top 1
1. score=0.9859553088284161 precursor=500.25 title=library exact-ish match
```

注：默认前体窗口 ±0.5 Da，示例库中前体差 14 Da 的类似物与远前体谱图被过滤；比较类似物请用 `compare` 看 modified cosine，或调大 `precursor_tolerance`。

## API

```moonbit
// 解析
pub fn parse_mgf(text : String) -> Result[Array[Spectrum], String]
pub fn parse_msp(text : String) -> Result[Array[Spectrum], String]
pub fn parse_mzml(text : String) -> Result[Array[Spectrum], String]
pub fn write_mgf(spectra : Array[Spectrum]) -> String

// 预处理（默认：相对强度阈值 0.01、保留全部峰、sqrt 变换）
pub fn preprocess(
  spec : Spectrum,
  min_relative_intensity~ : Double = 0.01,
  top_n~ : Int = 0,
  sqrt_transform~ : Bool = true,
) -> Spectrum
pub fn l2_normalize(spec : Spectrum) -> Spectrum
pub fn merge_peaks(spec : Spectrum, tolerance~ : Double = 0.02) -> Spectrum
pub fn remove_precursor_peak(spec : Spectrum, tolerance~ : Double = 0.5) -> Spectrum
pub fn filter_mz_range(spec : Spectrum, min_mz : Double, max_mz : Double) -> Spectrum

// 相似度（默认 m/z 容差 0.02，分数区间 [0, 1]）
pub fn cosine_similarity(a : Spectrum, b : Spectrum, tolerance~ : Double = 0.02) -> Double
pub fn modified_cosine_similarity(a : Spectrum, b : Spectrum, tolerance~ : Double = 0.02) -> Double
pub fn score_detailed(query : Spectrum, reference : Spectrum, tolerance~ : Double = 0.02, modified~ : Bool = false, symmetric~ : Bool = false) -> ScoreDetails
pub fn tanimoto_similarity(a : Spectrum, b : Spectrum, tolerance~ : Double = 0.02) -> Double
pub fn spectral_entropy(spec : Spectrum) -> Double
pub fn spectral_entropy_similarity(a : Spectrum, b : Spectrum, tolerance~ : Double = 0.02) -> Double

// 加合离子与同位素
pub fn neutral_mass(precursor_mz : Double, charge : Int, adduct : String, isotope_index~ : Int = 0) -> Double?

// 中性丢失与聚类
pub fn neutral_loss_spectrum(spec : Spectrum) -> Spectrum
pub fn neutral_loss_cosine_similarity(a : Spectrum, b : Spectrum, tolerance~ : Double = 0.02) -> Double
pub fn cluster_spectra(spectra : Array[Spectrum], threshold~ : Double = 0.8, tolerance~ : Double = 0.02) -> Array[SpectrumCluster]
pub fn SpectrumCluster::representative(self : SpectrumCluster) -> Spectrum
pub fn SpectrumCluster::members(self : SpectrumCluster) -> Array[Int]

// JSON 导出
pub fn spectrum_to_json(spec : Spectrum) -> String
pub fn search_results_to_json(hits : Array[SearchHit]) -> String

// 检索（precursor_tolerance 传负数关闭前体过滤）
pub fn search_library(
  query : Spectrum,
  library : Array[Spectrum],
  top_k~ : Int = 10,
  precursor_tolerance~ : Double = 0.5,
  fragment_tolerance~ : Double = 0.02,
) -> Array[SearchHit]

// 倒排索引检索（分数与 search_library 一致，零分谱省略）
pub fn build_index(library : Array[Spectrum], bin_width~ : Double = 1.0) -> SpectralIndex
pub fn SpectralIndex::size(self : SpectralIndex) -> Int
pub fn SpectralIndex::search(
  self : SpectralIndex,
  query : Spectrum,
  top_k~ : Int = 10,
  precursor_tolerance~ : Double = 0.5,
  fragment_tolerance~ : Double = 0.02,
) -> Array[SearchHit]
```

`Peak` 和 `Spectrum` 提供 `::new` 构造方法。`SearchHit` 由检索函数返回。三种类型都提供字段访问方法（`mz()`、`intensity()`、`title()`、`precursor_mz()`、`charge()`、`peaks()`、`index()`、`score()`）。

使用示例：

```moonbit
match @moonspec.parse_mgf(mgf_text) {
  Ok([]) => println("没有谱图")
  Ok(spectra) => {
    let query = @moonspec.preprocess(spectra[0])
    let library = spectra.map(s => @moonspec.preprocess(s))
    let hits = @moonspec.search_library(query, library, top_k=5)
    // hits[0].title(), hits[0].score(), ...
  }
  Err(e) => println(e)
}
```

### mzML 读取与 MGF 写出

`parse_mzml` 读取未带元素前缀、使用内联 `cvParam` 的 mzML 文件，跳过非 MS2 谱图。谱图 ID 用作标题，前体 m/z 和电荷取自第一个 `selectedIon`，缺省值均为 0。支持 Base64 中的空白。纯 MoonBit zlib 解码支持存储块、固定霍夫曼块和动态霍夫曼块，并验证 Adler-32 校验和。每个 zlib 数组的解压上限为 64 MiB，存在 `defaultArrayLength` 时也受声明长度限制。Numpress 压缩和 zlib 预置字典会返回错误。

合成示例 `examples/library.mzML` 的 MS2 谱图 `scan=2` 前体 m/z 为 500.25，电荷为 2，峰为 (100.0, 1000.0) 和 (200.5, 500.0)。可用 `write_mgf(spectra)` 将解析结果转换为 MGF。写出时标题内的换行会替换为空格，峰值应为有限数值。MGF 和 MSP 均保留电荷符号，支持 `2-` 和 `-2`。MGF 缺少 `TITLE=` 时使用 GNPS 的 `NAME=`。

### Tanimoto 相似度与中性质量

`tanimoto_similarity` 将强度为正且 m/z 有限的峰视为出现，重复 m/z 只计一次。它在给定容差内做最大一对一匹配，用匹配数除以两个谱图峰位置的并集大小。并集为空时返回 0。

`neutral_mass` 支持 `[M+H]+`、`[M+Na]+`、`[M+K]+`、`[M+NH4]+`、`[M-H]-`、`[M+Cl]-`、`[M+2H]2+` 和 `[M-2H]2-`。电荷必须与加合离子的符号和价态一致。对每个 `isotope_index` 指定的 ¹³C 替换，从中性质量减去约 1.003355 Da。无效输入返回 `None`。负离子模式中，如果输入格式只保留电荷绝对值，需要根据离子模式传入负电荷。

```moonbit
let mass = @moonspec.neutral_mass(98.99272353, -1, "[M-H]-")
```

### 中性丢失、聚类与 JSON 导出

`neutral_loss_spectrum` 保留原谱图的标题、前体 m/z、电荷与入选碎片峰的强度，用 `precursor_mz - fragment_mz` 替换峰坐标并升序排列。仅保留正且有限的差值，前体 m/z 缺失、非正或非有限时返回空峰列表。`neutral_loss_cosine_similarity` 在这些差值上计算余弦相似度，任一丢失谱为空时返回 0。

`cluster_spectra` 按输入顺序处理谱图，归入第一个代表谱图余弦分数达到阈值的组，否则创建新组。各组首个成员固定为代表谱图。`members()` 返回包含代表谱图在内的成员下标，从 0 开始。输入顺序会影响分组结果。

JSON 保留峰与检索结果的原有顺序，转义标题中的特殊字符，并将非有限数值编码为 `null`。

```moonbit
let a = @moonspec.Spectrum::new("A", 500.25, 1, [@moonspec.Peak::new(100.5, 1.0)])
let b = @moonspec.Spectrum::new("B", 514.25, 1, [@moonspec.Peak::new(114.5, 1.0)])
let c = @moonspec.Spectrum::new("C", 500.25, 1, [@moonspec.Peak::new(100.5, 2.0)])
println(@moonspec.neutral_loss_cosine_similarity(a, b))
for cluster in @moonspec.cluster_spectra([a, b, c], threshold=0.8) {
  let members = cluster.members().map(fn(i) { i.to_string() }).join(", ")
  println("\{cluster.representative().title()}: [\{members}]")
}
println(@moonspec.spectrum_to_json(a))
println(@moonspec.search_results_to_json(@moonspec.search_library(a, [b, c])))
```

实际输出

```text
1
A: [0, 2]
B: [1]
{"title":"A","precursor_mz":500.25,"charge":1,"peaks":[{"mz":100.5,"intensity":1}]}
[{"index":1,"title":"C","precursor_mz":500.25,"score":1}]
```

## 算法说明与引用

- **峰匹配**：`a` 的峰按强度降序处理，每个峰取容差内最近的未用 `b` 峰（贪心一对一匹配）。
- **余弦**：匹配峰强度点积 / 两谱 L2 范数之积。强度按传入值使用，常规流程先 `preprocess` 做 sqrt 变换。
- **修正余弦**：匹配条件额外允许 `|mz_a + (precursor_b - precursor_a) - mz_b| <= tolerance`。
- **谱熵相似度**：两谱各自归一化到总强度 1，匹配峰取平均、未匹配峰减半合并，`score = 1 - (2·H_merged - H_a - H_b) / ln(4)`。相同谱得 1，无重叠谱近 0。公式出自 Li et al., "Spectral entropy outperforms MS/MS dot product similarity for small-molecule compound identification", *Nature Methods* 18, 1524–1531 (2021)。
- **修正余弦**：源于 GNPS 分子网络中用于类似物发现的 modified cosine（Watrous et al., *PNAS* 109, E1743–E1751, 2012）。

## 匹配详情与对称模式

```moonbit
let result = @moonspec.score_detailed(query, reference, modified=true, symmetric=true, tolerance=0.02)
println(result.score)
println(result.matched_count)
```

默认使用普通余弦和原有的查询优先贪心算法。设置 `modified=true` 允许前体差平移。设置 `symmetric=true` 后，按前体平移方向、峰数和原始峰序列确定统一的贪心匹配方向，交换输入仍得到相同分数。该算法不保证全局最优。`pairs` 保留查询与参考方向，含双方 m/z、原始强度、过滤无效峰后的索引和 `match_type`（`Direct` 或 `Shifted`）。`query_coverage` 和 `reference_coverage` 分别为各自匹配强度之和占总强度的比例，总强度为零时返回 0。

## 性能说明

- 对 n 个查询峰，在按 m/z 排序的 m 个参考峰中二分查找容差窗口。排序后匹配开销为 O(n log m + w)，w 为所有窗口内检查的候选峰总数。密集窗口仍可能达到 O(n·m)。
- `search_library` 在一次检索中复用查询谱的缩放强度、L2 范数及强度顺序。`build_index` 额外缓存参考谱的缩放强度、范数和 m/z 顺序，以内存换取重复查询速度。倒排索引先按分桶筛选候选谱，默认桶宽 1.0 Da。
- 两种检索均使用有界堆保留 Top-K，分数相同时库索引较小者优先。负数 K 仍返回全部命中。

### 基准测试

在同一环境使用 MoonBit 0.1.20261218 执行 `moon bench`，下表为各运行一次的均值。

| 操作 | v0.7.0 | v0.8.0 |
| --- | ---: | ---: |
| 余弦相似度（每谱 32 峰） | 6.67 µs | 4.16 µs |
| 暴力检索（1,000 条谱图） | 6.41 ms | 1.62 ms |
| 倒排索引检索（1,000 条谱图） | 72.70 µs | 18.73 µs |

合成谱库每谱 32 峰，共用同一前体 m/z。查询只与 10 条谱图共享碎片分桶，两种检索均使用默认 Top-10。建库与建索引不计时。在 [GNPS 样本](validation/RESULTS.md) 上，暴力检索快于索引检索，性能取决于候选谱分布和过滤条件。

## 测试

```bash
moon test
```

单元测试覆盖 MGF / MSP / mzML 解析与报错、MGF 往返一致性、预处理、峰合并与去噪、各相似度的手算示例、检索过滤与排序、倒排索引与暴力检索的分数一致性，以及空谱图、单峰、容差边界等边界情况。聚类测试验证阈值边界与成员顺序，JSON 测试验证字段、转义及非有限数值。

## 路线图

- 更多相似度（加权余弦、MS2DeepScore 风格嵌入接口）

## 许可证

MIT，见 [LICENSE](LICENSE)。

本项目为 MoonBit 线上开源黑客松 2026–2027 参赛项目，源于参赛者的小分子质谱预测研究需求；AI 辅助编程，参赛者负责目标、设计与质量把关。
