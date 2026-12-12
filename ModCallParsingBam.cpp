#include "ModCallParsingBam.h"
#include "PhasingGraph.h"
#include "Util.h"

#include "htslib/sam.h"
#include "htslib/thread_pool.h"
#include "htslib/hts_endian.h"
#include <algorithm>
#include <climits>
#include <cmath>
#include <fstream>
#include <future>
#include <iostream>
#include <sstream>
#include <string.h>
#include <typeinfo>
#include <zlib.h>

MethFastaParser::MethFastaParser(std::string fastaFile,
                                 std::vector<ReferenceChromosome> &chrInfo) {
  if (fastaFile == "") {
    return;
  }

  // names and lengths only; each chromosome's sequence is read by
  // fetchSequence when that chromosome is processed
  faidx_t *fai = fai_load(fastaFile.c_str());
  int fai_nseq = faidx_nseq(fai);
  for (int i = 0; i < fai_nseq; i++) {
    const char *seqname = faidx_iseq(fai, i);
    chrInfo.emplace_back(seqname, faidx_seq_len(fai, seqname));
  }
  fai_destroy(fai);
}

std::string MethFastaParser::fetchSequence(const std::string &fastaFile,
                                           const ReferenceChromosome &chr) {
  // a reader is not shared between threads
  FastaReader reader(fastaFile);
  int ref_len = 0;
  return reader.fetch(chr.name, 0, chr.length + 1, ref_len, false);
}

MethFastaParser::~MethFastaParser() {}

const char *methGenotypeString(uint8_t gt) {
  switch (gt) {
  case METH_GT_HET:
    return "0/1";
  case METH_GT_HOM_MOD:
    return "1/1";
  case METH_GT_HOM_UNMOD:
    return "0/0";
  default:
    return "";
  }
}

MethPosTable::Block *MethPosTable::blockFor(int pos) {
  const long b = blockOf(pos);
  if (blocks.empty() || b < firstBlock || b >= firstBlock + long(blocks.size())) {
    return nullptr;
  }
  return &blocks[b - firstBlock];
}

namespace {
bool entryBefore(const MethPosTable::value_type &entry, int pos) {
  return entry.first < pos;
}
} // namespace

MethPosTable::iterator MethPosTable::find(int pos) {
  Block *block = blockFor(pos);
  if (block != nullptr) {
    auto it = std::lower_bound(block->begin(), block->end(), pos, entryBefore);
    if (it != block->end() && it->first == pos) {
      return iterator(this, blockOf(pos) - firstBlock, it - block->begin());
    }
  }
  return end();
}

MethPosTable::const_iterator MethPosTable::find(int pos) const {
  const Block *block = blockFor(pos);
  if (block != nullptr) {
    auto it = std::lower_bound(block->begin(), block->end(), pos, entryBefore);
    if (it != block->end() && it->first == pos) {
      return const_iterator(this, blockOf(pos) - firstBlock, it - block->begin());
    }
  }
  return end();
}

MethPosInfo &MethPosTable::operator[](int pos) {
  const long b = blockOf(pos);
  if (blocks.empty()) {
    firstBlock = b;
    blocks.resize(1);
  } else if (b < firstBlock) {
    blocks.insert(blocks.begin(), size_t(firstBlock - b), Block());
    trimmed += size_t(firstBlock - b);
    firstBlock = b;
  } else if (b >= firstBlock + long(blocks.size())) {
    blocks.resize(size_t(b - firstBlock + 1));
  }
  Block &block = blocks[b - firstBlock];
  auto it = std::lower_bound(block.begin(), block.end(), pos, entryBefore);
  if (it == block.end() || it->first != pos) {
    it = block.insert(it, value_type(pos, MethPosInfo()));
  }
  return it->second;
}

void MethPosTable::shrinkBefore(int pos) {
  if (blocks.empty()) {
    return;
  }
  const long last = blockOf(pos) - firstBlock; // the block of pos is kept open
  for (; long(trimmed) < last && trimmed < blocks.size(); trimmed++) {
    blocks[trimmed].shrink_to_fit();
  }
}

PackedReference::PackedReference(const std::string &seq)
    : len(seq.size()), bases((seq.size() + 3) / 4, 0) {
  // 0-3: A C G T, 4-7: a c g t, 8: any other character
  uint8_t kind[256];
  std::fill(kind, kind + 256, uint8_t(8));
  const char *upper = "ACGT", *lower = "acgt";
  for (uint8_t k = 0; k < 4; k++) {
    kind[uint8_t(upper[k])] = k;
    kind[uint8_t(lower[k])] = k + 4;
  }
  for (size_t i = 0; i < len; i++) {
    const char c = seq[i];
    const uint8_t k = kind[uint8_t(c)];
    if (k < 8) {
      bases[i >> 2] |= uint8_t((k & 3) << ((i & 3) * 2));
      if (k >= 4) {
        if (!lowercase.empty() && lowercase.back().end == i) {
          lowercase.back().end++;
        } else {
          lowercase.push_back({uint32_t(i), uint32_t(i + 1), 0});
        }
      }
    } else if (!other.empty() && other.back().end == i && other.back().c == c) {
      other.back().end++;
    } else {
      other.push_back({uint32_t(i), uint32_t(i + 1), c});
    }
  }
  bases.shrink_to_fit();
  other.shrink_to_fit();
  lowercase.shrink_to_fit();
}

const PackedReference::Run *
PackedReference::findRun(const std::vector<Run> &runs, size_t pos) {
  // the last run that starts at or before pos
  auto it = std::upper_bound(
      runs.begin(), runs.end(), pos,
      [](size_t p, const Run &run) { return p < run.start; });
  if (it == runs.begin()) {
    return nullptr;
  }
  --it;
  return pos < it->end ? &*it : nullptr;
}

char PackedReference::at(size_t pos) const {
  if (const Run *run = findRun(other, pos)) {
    return run->c;
  }
  const char base = "ACGT"[(bases[pos >> 2] >> ((pos & 3) * 2)) & 3];
  return findRun(lowercase, pos) ? char(base - 'A' + 'a') : base;
}

namespace {
// complement of a base code (seq_nt16_str order)
const int seqiRc[16] = {0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15};

// a skip count of one to nine digits
bool readSkipCount(const char *&cp, long long &value) {
  const char *start = cp;
  value = 0;
  while (*cp >= '0' && *cp <= '9') {
    value = value * 10 + (*cp - '0');
    cp++;
  }
  return cp > start && cp - start <= 9;
}

bool isLetter(char c) { return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z'); }
} // namespace

ReadBaseMods::ReadBaseMods()
    : htsRead(nullptr), htsState(nullptr), nextEvent(0), nLists(0), seqPos(0) {
  std::fill(havePositions, havePositions + 16, false);
}

ReadBaseMods::~ReadBaseMods() {
  if (htsState) {
    hts_base_mod_state_free(htsState);
  }
}

int ReadBaseMods::load(const bam1_t &aln) {
  htsRead = &aln;
  events.clear();
  modBuf.clear();
  nextEvent = 0;
  seqPos = 0;
  std::fill(havePositions, havePositions + 16, false);
  if (htsState) {
    hts_base_mod_state_free(htsState);
    htsState = nullptr;
  }
  if (decode(aln)) {
    return 0;
  }
  events.clear();
  modBuf.clear();
  htsState = hts_base_mod_state_alloc();
  return bam_parse_basemod(&aln, htsState);
}

int ReadBaseMods::next(hts_base_mod *mods, int n_mods, int *pos) {
  if (htsState) {
    return bam_next_basemod(htsRead, htsState, mods, n_mods, pos);
  }
  if (nextEvent >= events.size()) {
    // as htslib: the position moves to the end of the read once
    if (seqPos < htsRead->core.l_qseq) {
      *pos = seqPos = htsRead->core.l_qseq;
    }
    return 0;
  }
  const Event &e = events[nextEvent++];
  for (int i = 0; i < e.n && i < n_mods; i++) {
    mods[i] = modBuf[e.first + i];
  }
  *pos = e.pos;
  seqPos = e.pos + 1;
  return e.n;
}

const std::vector<int> &ReadBaseMods::basePositions(const bam1_t &aln, int base) {
  std::vector<int> &found = positions[base];
  if (havePositions[base]) {
    return found;
  }
  havePositions[base] = true;
  found.clear();
  const uint8_t *seq = bam_get_seq(&aln);
  const int len = aln.core.l_qseq;
  const int nBytes = (len + 1) / 2;
  const uint64_t ones = 0x1111111111111111ULL;
  const uint64_t low = 0x0F0F0F0F0F0F0F0FULL;
  const uint64_t pattern = ones * uint64_t(base);
  // 16 bases at a time; a base is a 4-bit code, the first one in the high half of a byte
  for (int byte = 0; byte < nBytes; byte += 8) {
    uint64_t w = 0;
    memcpy(&w, seq + byte, size_t(std::min(8, nBytes - byte)));
    w = ((w & low) << 4) | ((w >> 4) & low); // now 4-bit group k is base 2 * byte + k
    uint64_t x = w ^ pattern;
    x |= x >> 1;
    x |= x >> 2;
    for (uint64_t m = ~x & ones; m; m &= m - 1) {
      const int q = 2 * byte + (__builtin_ctzll(m) >> 2);
      if (q >= len) {
        break;
      }
      found.push_back(q);
    }
  }
  return found;
}

bool ReadBaseMods::decode(const bam1_t &aln) {
  nLists = 0;
  uint8_t *mm = bam_aux_get(&aln, "MM");
  if (!mm) {
    mm = bam_aux_get(&aln, "Mm");
  }
  if (!mm) {
    return true; // no modifications
  }
  if (mm[0] != 'Z') {
    return false;
  }
  uint8_t *ml = bam_aux_get(&aln, "ML");
  if (!ml) {
    ml = bam_aux_get(&aln, "Ml");
  }
  if (ml && (ml[0] != 'B' || ml[1] != 'C')) {
    return false;
  }
  const uint8_t *mlEnd = ml ? ml + 6 + le_to_u32(ml + 2) : nullptr;
  if (ml) {
    ml += 6;
  }
  const bool reverse = bam_is_rev(&aln);

  // [ACGTU][+-][a-zA-Z]+[.?]?(,\d+)*; repeated
  const char *cp = (const char *)mm + 1;
  while (*cp) {
    int base;
    switch (*cp++) {
    case 'A': base = 1; break;
    case 'C': base = 2; break;
    case 'G': base = 4; break;
    case 'T':
    case 'U': base = 8; break;
    default: return false; // N, or malformed
    }
    if (*cp != '+' && *cp != '-') {
      return false;
    }
    const int strand = (*cp++ == '-');
    const char *codes = cp;
    while (isLetter(*cp)) {
      cp++;
    }
    const int stride = int(cp - codes);
    if (stride == 0 || stride > 16 || nLists + stride > 64) {
      return false; // ChEBI code, or malformed
    }
    if (*cp == '.' || *cp == '?') {
      cp++;
    }
    counts.clear();
    while (*cp == ',') {
      cp++;
      long long skip;
      if (!readSkipCount(cp, skip)) {
        return false;
      }
      counts.push_back(skip);
    }
    if (*cp != ';') {
      return false;
    }
    cp++;
    const long long nCounts = (long long)counts.size();
    if (ml && ml + nCounts * stride > mlEnd) {
      return false;
    }

    // the read gives the bases in reverse complement when reverse is set;
    // the skip counts go along the original read
    const std::vector<int> &where = basePositions(aln, reverse ? seqiRc[base] : base);
    const long long nBases = (long long)where.size();
    long long total = 0;
    for (long long skip : counts) {
      total += skip + 1;
    }
    if (total > nBases) {
      // htslib warns (forward) or fails (reverse)
      return false;
    }
    for (int code = 0; code < stride; code++) {
      if (nLists == lists.size()) {
        lists.emplace_back();
      }
      ModList &list = lists[nLists++];
      list.mod.modified_base = codes[code];
      list.mod.canonical_base = seq_nt16_str[base];
      list.mod.strand = strand;
      list.mod.qual = -1;
      list.pos.clear();
      list.qual.clear();
      long long index = -1;
      if (!reverse) {
        for (long long k = 0; k < nCounts; k++) {
          index += counts[k] + 1;
          list.pos.push_back(where[index]);
          list.qual.push_back(ml ? ml[code + k * stride] : -1);
        }
      } else {
        // the last count is the leftmost modification
        index = nBases - total;
        for (long long k = nCounts - 1; k >= 0; k--) {
          list.pos.push_back(where[index]);
          list.qual.push_back(ml ? ml[code + k * stride] : -1);
          index += counts[k] + 1;
        }
      }
    }
    if (ml) {
      ml += nCounts * stride;
    }
  }

  // merge by position; at one position, in tag order
  heads.assign(nLists, 0);
  while (true) {
    int at = INT_MAX;
    for (size_t l = 0; l < nLists; l++) {
      if (heads[l] < lists[l].pos.size() && lists[l].pos[heads[l]] < at) {
        at = lists[l].pos[heads[l]];
      }
    }
    if (at == INT_MAX) {
      break;
    }
    Event e = {at, 0, int(modBuf.size())};
    for (size_t l = 0; l < nLists; l++) {
      ModList &list = lists[l];
      if (heads[l] < list.pos.size() && list.pos[heads[l]] == at) {
        hts_base_mod mod = list.mod;
        mod.qual = list.qual[heads[l]];
        modBuf.push_back(mod);
        e.n++;
        heads[l]++;
      }
    }
    events.push_back(e);
  }
  return true;
}

MethBamParser::MethBamParser(std::string inputChrName,
                             ModCallParameters &in_params,
                             MethSnpParser &snpMap, const std::string &ref_string)
    : chrName(inputChrName), reference(ref_string) {
  params = &in_params;
  refstartpos = 0;
  chrMethMap = new MethPosTable;
  readStartEndMap = new std::map<int, std::pair<int, int>>;

  currentVariants = new std::map<int, SnpVariant>;

  if (snpMap.hasValidSnpData()) {
    (*currentVariants) = snpMap.getVariants_markindel(chrName, ref_string);
  }

  firstVariantIter = currentVariants->begin();
}

MethBamParser::~MethBamParser() {
  delete chrMethMap;
  delete readStartEndMap;
  delete currentVariants;
}

bool MethBamParser::isValidAlignment(const bam1_t *aln) const {
  // Intentionally different from phase/haplotag filters: fixed qual>=1;
  // supplementary (0x800) alignments are excluded.
  int flag = aln->core.flag;
  return aln->core.qual >= 1
         && (flag & 0x4) == 0   // not unmapped
         && (flag & 0x100) == 0 // not secondary
         && (flag & 0x400) == 0 // not duplicate
         && (flag & 0x800) == 0;
}

bool MethBamParser::extractSnpAllele(
    std::map<int, SnpVariant>::iterator &currentVariantIter, int ref_pos,
    int length, int querypos, int cigaridx, int aln_core_n_cigar,
    const uint32_t *cigar, const bam1_t &aln, ModReadVariant *tmpReadResult) {
  while (currentVariantIter != currentVariants->end() &&
         currentVariantIter->first < ref_pos + length) {
    int variantPos = currentVariantIter->first;
    if (variantPos >= ref_pos) {
      int refAlleleLen = currentVariantIter->second.Ref.length();
      int altAlleleLen = currentVariantIter->second.Alt.length();
      int offset = variantPos - ref_pos;
      int base_q = 0;
      int allele = -1;

      if (querypos + offset + 1 > int(aln.core.l_qseq)) {
        return false;
      }

      if (refAlleleLen == 1 && altAlleleLen == 1) {
        char base =
            seq_nt16_str[bam_seqi(bam_get_seq(&aln), querypos + offset)];
        if (base == currentVariantIter->second.Ref[0])
          allele = 0;
        else if (base == currentVariantIter->second.Alt[0])
          allele = 1;

        base_q = bam_get_qual(&aln)[querypos + offset];
      }

      if (refAlleleLen == 1 && altAlleleLen != 1 &&
          cigaridx + 1 < aln_core_n_cigar) {
        if (ref_pos + length - 1 == variantPos &&
            bam_cigar_op(cigar[cigaridx + 1]) == 1) {
          allele = 1;
        } else {
          allele = 0;
        }
        base_q = -4;

        if (currentVariantIter->second.is_danger) {
          base_q = -5;
        }
      }

      if (refAlleleLen != 1 && altAlleleLen == 1 &&
          cigaridx + 1 < aln_core_n_cigar) {
        if (ref_pos + length - 1 == variantPos &&
            bam_cigar_op(cigar[cigaridx + 1]) == 2) {
          allele = 1;
        } else {
          allele = 0;
        }
        base_q = -4;

        if (currentVariantIter->second.is_danger) {
          base_q = -5;
        }
      }

      if (allele != -1) {
        tmpReadResult->variantVec.emplace_back(variantPos, allele, base_q,
                                               VariantType::SNP);
        (*chrMethMap)[variantPos].variantType = VariantType::SNP;
      }
    }
    currentVariantIter++;
  }
  return true;
}

void MethBamParser::classifyMethylationBase(
    int &n, int &pos, hts_base_mod *mods, int querypos, int length,
    int refpos, const bam1_t &aln, ModReadVariant *tmpReadResult) {
  while (true) {
    // query positions [querypos, querypos + length) belong to this operation
    if (pos >= querypos + length) {
      break;
    }
    if (n <= 0) {
      break;
    }

    int methrpos;
    if (bam_is_rev(&aln)) {
      methrpos = pos - querypos + refpos - 1;
    } else {
      methrpos = pos - querypos + refpos;
    }

    if (int(reference.length()) < methrpos) {
      break;
    }

    for (int j = 0; j < n && j < 5; j++) {
      if (mods[j].modified_base != 109) {
        continue;
      }
      auto it = chrMethMap->find(methrpos);
      const bool found = it != chrMethMap->end();
      if (found && it->second.variantType != VariantType::MOD) {
        continue;
      }
      MethPosInfo &info = found ? it->second : (*chrMethMap)[methrpos];
      const uint32_t readIdx = uint32_t(nameStart.size() - 1);
      if (mods[j].qual >= params->modThreshold * 255) {
        info.methreadcnt++;
        info.variantType = VariantType::MOD;
        info.strand = (bam_is_rev(&aln) ? 1 : 0);
        info.readCalls.push_back(readIdx << 1);
        tmpReadResult->variantVec.emplace_back(methrpos, 0, 60,
                                               VariantType::MOD);
      } else if (mods[j].qual <= params->unModThreshold * 255) {
        info.canonreadcnt++;
        info.variantType = VariantType::MOD;
        info.readCalls.push_back(readIdx << 1 | 1);
        tmpReadResult->variantVec.emplace_back(methrpos, 1, 60,
                                               VariantType::MOD);
      } else {
        info.noisereadcnt++;
        info.variantType = VariantType::MOD;
      }
    }
    n = baseMods.next(mods, 5, &pos);
  }
}

bool MethBamParser::handleDeletionInHomopolymer(
    std::map<int, SnpVariant>::iterator &currentVariantIter, int ref_pos,
    int length, int querypos, const bam1_t &aln,
    ModReadVariant *tmpReadResult) {
  int del_len = length;
  if (ref_pos + del_len + 1 == currentVariantIter->first) {
    return true;
  }

  if (currentVariantIter->first < ref_pos ||
      currentVariantIter->first >= ref_pos + del_len) {
    return true;
  }

  // homopolymerLength() at the variant, taken when the variants were loaded
  if (currentVariantIter->second.homopolymer < 3) {
    return true;
  }

  int refAlleleLen = currentVariantIter->second.Ref.length();
  int altAlleleLen = currentVariantIter->second.Alt.length();
  int base_q = 0;

  if (querypos + 1 > aln.core.l_qseq) {
    return false;
  }

  int allele = -1;
  if (refAlleleLen == 1 && altAlleleLen == 1) {
    char base = seq_nt16_str[bam_seqi(bam_get_seq(&aln), querypos)];
    if (base == currentVariantIter->second.Ref[0]) {
      allele = 0;
    } else if (base == currentVariantIter->second.Alt[0]) {
      allele = 1;
    }
    base_q = bam_get_qual(&aln)[querypos];
  } else if (refAlleleLen != 1 && altAlleleLen == 1) {
    allele = 1;
    base_q = -4;
  }

  if (allele != -1) {
    tmpReadResult->variantVec.emplace_back(currentVariantIter->first, allele,
                                           base_q, VariantType::SNP);
    (*chrMethMap)[currentVariantIter->first].variantType = VariantType::SNP;
    currentVariantIter++;
  }

  return true;
}

void MethBamParser::updateDepthBoundary(int refstart, int refpos,
                                        bool is_reverse) {
  int refend = (is_reverse ? refpos : refpos + 1);

  if (is_reverse) {
    (*readStartEndMap)[refstart + 1].second += 1;
    (*readStartEndMap)[refend].second -= 1;
  } else {
    (*readStartEndMap)[refstart + 1].first += 1;
    (*readStartEndMap)[refend].first -= 1;
  }
}

void MethBamParser::detectMeth(std::string chrName, int lastSNPPos,
                               htsThreadPool &threadPool,
                               std::vector<ModReadVariant> &readVariantVec) {
  // record SNP start iter
  std::map<int, SnpVariant>::iterator tmpFirstVariantIter = firstVariantIter;
  for (auto bamFile : params->bamFileVec) {
    firstVariantIter = tmpFirstVariantIter;
    samFile *fp_in = hts_open(bamFile.c_str(), "r");
    hts_set_fai_filename(fp_in, params->fastaFile.c_str());
    bam_hdr_t *bamHdr = sam_hdr_read(fp_in);
    bam1_t *aln = bam_init1();
    hts_idx_t *idx = sam_index_load(fp_in, bamFile.c_str());

    if (idx == nullptr) {
      std::cout << "ERROR: Cannot open index for bam file\n";
      exit(1);
    }

    std::string range = chrName + ":1-" + std::to_string(lastSNPPos);
    hts_itr_t *iter = sam_itr_querys(idx, bamHdr, range.c_str());
    // the iterator keeps its own chunk offsets; the index is not needed while reading
    hts_idx_destroy(idx);

    hts_set_opt(fp_in, HTS_OPT_THREAD_POOL, &threadPool);

    while (sam_itr_next(fp_in, iter, aln) >= 0) {
      if (!isValidAlignment(aln)) {
        continue;
      }
      parse_CIGAR(*bamHdr, *aln, readVariantVec);
    }

    hts_itr_destroy(iter);
    bam_hdr_destroy(bamHdr);
    bam_destroy1(aln);
    sam_close(fp_in);
  }
}

void MethBamParser::parse_CIGAR(const bam_hdr_t &bamHdr, const bam1_t &aln,
                                std::vector<ModReadVariant> &readVariantVec) {
  // see detail https://github.com/samtools/htslib/blob/develop/sam_mods.c

  if (baseMods.load(aln) < 0) {
    return;
  }
  ModReadVariant *tmpReadResult = new ModReadVariant();
  (*tmpReadResult).read_name = bam_get_qname(&aln);
  // the current read is the last name in the list
  nameStart.push_back(readNames.size());
  readNames += (*tmpReadResult).read_name;
  (*tmpReadResult).reference_start = aln.core.pos;
  (*tmpReadResult).is_reverse = bam_is_rev(&aln);

  int refstart = aln.core.pos;
  // reads come by start, so the positions well before this read are complete
  chrMethMap->shrinkBefore(refstart - 2);
  // forward strand is checked from head to tail
  // reverse strand is checked from tail to head
  int refpos = (bam_is_rev(&aln) ? refstart + 1 : refstart);
  int ref_pos = aln.core.pos;
  // auto qmethiter = (align.is_reverse ? align.queryMethVec.end()-1 :
  // align.queryMethVec.begin() );
  int querypos = 0;
  int aln_core_n_cigar = aln.core.n_cigar;
  uint32_t *cigar = bam_get_cigar(&aln);

  hts_base_mod mods[5];
  int pos;
  int n = baseMods.next(mods, 5, &pos);
  if (n <= 0) {
    delete tmpReadResult;
    return;
  }

  while (firstVariantIter != currentVariants->end() &&
         (*firstVariantIter).first < ref_pos) {
    firstVariantIter++;
  }
  // set variant start for current alignment
  std::map<int, SnpVariant>::iterator currentVariantIter = firstVariantIter;

  // Parse CIGAR
  for (int cigaridx = 0; cigaridx < int(aln.core.n_cigar); cigaridx++) {

    int cigar_op = bam_cigar_op(cigar[cigaridx]);
    int length = bam_cigar_oplen(cigar[cigaridx]);
    if (cigar_op == 0 || cigar_op == 7 || cigar_op == 8) {
      if (!extractSnpAllele(currentVariantIter, ref_pos, length, querypos,
                            cigaridx, aln_core_n_cigar, cigar, aln,
                            tmpReadResult)) {
        delete tmpReadResult;
        return;
      }
    }
    // else break;
    //}

    // CIGAR operators: MIDNSHP=X correspond 012345678
    // 0: alignment match (can be a sequence match or mismatch)
    // 7: sequence match
    // 8: sequence mismatch

    if (cigar_op == 0 || cigar_op == 7 || cigar_op == 8) {
      classifyMethylationBase(n, pos, mods, querypos, length, refpos, aln,
                              tmpReadResult);
      querypos += length;
      refpos += length;
      ref_pos += length;
    }
    // 1: insertion to the reference
    else if (cigar_op == 1) {
      while (n > 0 && pos < querypos + length) {
        n = baseMods.next(mods, 5, &pos);
      }
      querypos += length;
    }
    // 2: deletion from the reference
    else if (cigar_op == 2) {
      if (reference.length() != 0) {
        if (currentVariantIter == currentVariants->end()) {
          refpos += length;
          ref_pos += length;
          continue;
        }
        if (!handleDeletionInHomopolymer(currentVariantIter, ref_pos, length,
                                         querypos, aln, tmpReadResult)) {
          delete tmpReadResult;
          return;
        }
      }
      refpos += length;
      ref_pos += length;
    }
    // 3: skipped region from the reference
    else if (cigar_op == 3) {
      refpos += length;
      ref_pos += length;
    }
    // 4: soft clipping (clipped sequences present in SEQ)
    else if (cigar_op == 4) {
      while (n > 0 && pos < querypos + length) {
        n = baseMods.next(mods, 5, &pos);
      }
      querypos += length;
    }
    // 5: hard clipping (clipped sequences NOT present in SEQ)
    // 6: padding (silent deletion from padded reference)
    // (consume neither the query nor the reference)
    else if (cigar_op == 5 || cigar_op == 6) {
    }
  }

  updateDepthBoundary(refstart, refpos, bam_is_rev(&aln));

  if ((*tmpReadResult).variantVec.size() > 0) {
    (*tmpReadResult).sort();
    readVariantVec.emplace_back((*tmpReadResult));
  }
  delete tmpReadResult;
}

std::string MethBamParser::buildInfoStr(const MethPosInfo &info) const {
  auto appendName = [this](std::string &s, uint32_t id) {
    const size_t end = id + 1 < nameStart.size() ? nameStart[id + 1] : readNames.size();
    s.append(readNames, nameStart[id], end - nameStart[id]);
  };
  std::string infostr;
  // MR lists the modified calls, then NR the unmodified ones
  for (uint32_t unmod = 0; unmod < 2; unmod++) {
    bool any = false;
    for (uint32_t call : info.readCalls) {
      if ((call & 1) != unmod) {
        continue;
      }
      if (!any) {
        infostr += unmod ? "NR=" : "MR=";
        any = true;
      }
      appendName(infostr, call >> 1);
      infostr += ",";
    }
    if (any) {
      infostr.back() = ';';
    }
  }

  return infostr;
}

// as std::string::substr(pos, 1) of the reference
std::string MethBamParser::referenceBase(int pos) const {
  if (size_t(pos) > reference.length()) {
    throw std::out_of_range("formatMethVcfLine: position past the reference");
  }
  return size_t(pos) < reference.length() ? std::string(1, reference.at(pos))
                                          : std::string();
}

std::string MethBamParser::formatMethVcfLine(
    int pos, const MethPosInfo &info, int chrLen) const {
  if (chrLen < pos)
    return "";
  return formatMethVcfLine(pos, info, referenceBase(pos), chrLen);
}

std::string MethBamParser::formatMethVcfLine(
    int pos, const MethPosInfo &info, const std::string &ref, int chrLen) const {
  if (chrLen < pos)
    return "";
  if (ref != "A" && ref != "T" && ref != "C" && ref != "G" &&
      ref != "a" && ref != "t" && ref != "c" && ref != "g")
    return "";

  std::string strandinfo;
  if (info.strand == 1)
    strandinfo = "RS=N;";
  else if (info.strand == 0)
    strandinfo = "RS=P;";
  else
    return "";

  std::string infostr = buildInfoStr(info);
  std::string samplestr = std::string(methGenotypeString(info.heterstatus)) + ":" +
                          std::to_string(info.methreadcnt) + ":" +
                          std::to_string(info.canonreadcnt) + ":" +
                          std::to_string(info.depth);

  return chrName + "\t" + std::to_string(pos + 1) + "\t" + "." + "\t" + ref +
         "\t" + "N" + "\t" + "." + "\t" + "PASS" + "\t" + strandinfo +
         infostr + "\t" + "GT:MD:UD:DP" + "\t" + samplestr + "\n";
}

void MethBamParser::exportResult(const std::string &chrName,
                                 int chrLen, std::vector<int> &passPosition,
                                 const std::function<void(const std::string &)> &write) {

  if (params->outputAllMod) {
    for (const auto &pair : *chrMethMap) {
      std::string line =
          formatMethVcfLine(pair.first, pair.second, chrLen);
      // a position that is not written (not a CpG call, or not A/C/G/T) does
      // not end the chromosome
      if (line.empty())
        continue;
      write(line);
    }
  } else {
    // the table as keepOutputPositions left it: whether it holds a position,
    // and the heterozygous ones
    auto held = [this](int p) {
      return std::binary_search(tablePositions.begin(), tablePositions.end(), p);
    };
    auto heterozygous = [this](int p) -> const OutputPosition * {
      auto it = std::lower_bound(
          hetPositions.begin(), hetPositions.end(), p,
          [](const OutputPosition &o, int q) { return o.pos < q; });
      return (it != hetPositions.end() && it->pos == p) ? &*it : nullptr;
    };
    auto line = [chrLen, this](const OutputPosition &o) {
      if (chrLen < o.pos)
        return std::string();
      if (o.pastReference)
        referenceBase(o.pos); // throws, as the reference lookup did
      return formatMethVcfLine(o.pos, o.info, o.ref, chrLen);
    };
    // used to track processed positions, avoid duplicate output
    std::set<int> processedPositions;
    // passPosition is already sorted, no need to sort again
    for (const auto &pos : passPosition) {
      // if the position is already processed, skip
      if (processedPositions.count(pos) > 0) {
        continue;
      }

      // process position pos; only heterozygous positions are written
      if (const OutputPosition *o = heterozygous(pos)) {
        std::string text = line(*o);
        if (text.empty())
          continue;
        write(text);
      }
      processedPositions.insert(pos);

      // process position pos+1
      int nextPos = pos + 1;
      if (held(nextPos) && processedPositions.count(nextPos) == 0) {
        if (const OutputPosition *o = heterozygous(nextPos)) {
          std::string text = line(*o);
          if (text.empty())
            continue;
          write(text);
        }
        processedPositions.insert(nextPos);
      }
    }
  }
}

void MethBamParser::keepOutputPositions() {
  if (params->outputAllMod) {
    return;
  }
  for (auto &entry : *chrMethMap) {
    tablePositions.push_back(entry.first);
    if (entry.second.heterstatus == METH_GT_HET) {
      const int pos = entry.first;
      const bool past = size_t(pos) > reference.length();
      hetPositions.push_back(
          {pos, std::move(entry.second), past ? std::string() : referenceBase(pos), past});
    }
  }
  tablePositions.shrink_to_fit();
  hetPositions.shrink_to_fit();
  delete chrMethMap;
  chrMethMap = new MethPosTable;
  reference = PackedReference(std::string());
}

ModCallVcfWriter::ModCallVcfWriter(
    ModCallParameters &params, const std::vector<ReferenceChromosome> &chrInfo)
    : vcfBuffer(chunkSize), chromosomes(chrInfo.size()) {
  // records come a line at a time; write them in large pieces
  vcf.rdbuf()->pubsetbuf(vcfBuffer.data(), vcfBuffer.size());
  vcf.open(params.resultPrefix + ".vcf", std::ios_base::out | std::ios_base::trunc);
  if (!vcf.is_open()) {
    std::cerr << "Fail to open output file :\n";
    return;
  }
  // set vcf header
  vcf << "##fileformat=VCFv4.2\n";
  vcf << "##INFO=<ID=RS,Number=.,Type=String,Description=\"Read Strand\">\n";
  vcf << "##INFO=<ID=MR,Number=.,Type=String,Description=\"Read "
         "Name of Modified position\">\n";
  vcf << "##INFO=<ID=NR,Number=.,Type=String,Description=\"Read "
         "Name of nonModified position\">\n";
  vcf << "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
  vcf << "##FORMAT=<ID=MD,Number=1,Type=Integer,Description="
         "\"Modified Depth\">\n";
  vcf << "##FORMAT=<ID=UD,Number=1,Type=Integer,Description="
         "\"Unmodified Depth\">\n";
  vcf << "##FORMAT=<ID=DP,Number=1,Type=Integer,Description="
         "\"Read Depth\">\n";
  for (const auto &chrIter : chrInfo) {
    vcf << "##contig=<ID=" << chrIter.name << ",length=" << chrIter.length
        << ">\n";
  }
  vcf << "##longphaseVersion=" << params.version << "\n";
  vcf << "##commandline=\"" << params.command << "\"\n";
  vcf << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n";
}

void ModCallVcfWriter::append(size_t i, const std::string &records) {
  Chromosome &c = chromosomes[i];
  // only finish(i) moves the front past i, so until then nothing else writes
  if (front.load(std::memory_order_acquire) == i) {
    if (!c.pending.empty())
      flush(i);
    vcf.write(records.data(), records.size());
    return;
  }
  c.pending += records;
  if (c.pending.size() >= chunkSize)
    flush(i);
}

void ModCallVcfWriter::flush(size_t i) {
  Chromosome &c = chromosomes[i];
  if (c.pending.empty())
    return;
  if (front.load(std::memory_order_acquire) == i) {
    vcf.write(c.pending.data(), c.pending.size());
    c.pending.clear();
    return;
  }
  Chunk chunk;
  chunk.size = c.pending.size();
  uLongf deflatedSize = compressBound(chunk.size);
  chunk.deflated.resize(deflatedSize);
  if (compress2(reinterpret_cast<Bytef *>(&chunk.deflated[0]), &deflatedSize,
                reinterpret_cast<const Bytef *>(c.pending.data()), chunk.size,
                1) != Z_OK) {
    throw std::runtime_error("modcall: cannot deflate the output");
  }
  chunk.deflated.resize(deflatedSize);
  chunk.deflated.shrink_to_fit();
  {
    std::lock_guard<std::mutex> lock(mutex);
    if (front == i) {
      // the chromosomes before were written meanwhile, and what this one held
      vcf.write(c.pending.data(), c.pending.size());
    } else {
      c.held.push_back(std::move(chunk));
    }
  }
  c.pending.clear();
}

static std::string inflateChunk(const std::string &deflated, size_t size) {
  std::string text(size, '\0');
  uLongf inflatedSize = size;
  if (uncompress(reinterpret_cast<Bytef *>(&text[0]), &inflatedSize,
                 reinterpret_cast<const Bytef *>(deflated.data()),
                 deflated.size()) != Z_OK ||
      inflatedSize != size) {
    throw std::runtime_error("modcall: cannot inflate the output");
  }
  return text;
}

void ModCallVcfWriter::writeHeld(Chromosome &c) {
  // inflate the next chunk while one is written
  std::future<std::string> next;
  for (size_t k = 0; k < c.held.size(); k++) {
    std::string text = k == 0 ? inflateChunk(c.held[k].deflated, c.held[k].size)
                              : next.get();
    if (k + 1 < c.held.size())
      next = std::async(std::launch::async, inflateChunk,
                        std::cref(c.held[k + 1].deflated), c.held[k + 1].size);
    vcf.write(text.data(), text.size());
  }
  std::vector<Chunk>().swap(c.held);
}

void ModCallVcfWriter::finish(size_t i) {
  flush(i);
  std::string().swap(chromosomes[i].pending);
  std::lock_guard<std::mutex> lock(mutex);
  chromosomes[i].finished = true;
  for (size_t f = front; f < chromosomes.size() && chromosomes[f].finished;) {
    f++;
    // what the next one held goes first, then it writes straight to the file
    if (f < chromosomes.size())
      writeHeld(chromosomes[f]);
    front.store(f, std::memory_order_release);
  }
}

void MethBamParser::computeSinglePositionGenotype() {
  for (MethPosTable::iterator chrmethmapIter = chrMethMap->begin();
       chrmethmapIter != chrMethMap->end(); chrmethmapIter++) {

    float methcnt = (*chrmethmapIter).second.methreadcnt;
    float nonmethcnt = (*chrmethmapIter).second.canonreadcnt;
    float depth = (*chrmethmapIter).second.depth;
    float noisereadcnt = depth - methcnt - nonmethcnt;

    if (methcnt < 0 || nonmethcnt < 0) {
      continue;
    }
    if (std::max(methcnt, nonmethcnt) == 0) {
      continue;
    }

    float heterRatio =
        std::min(methcnt, nonmethcnt) / std::max(methcnt, nonmethcnt);
    float noiseRatio = noisereadcnt / depth;

    if (heterRatio >= params->heterRatio && noiseRatio <= params->noiseRatio) {
      (*chrmethmapIter).second.heterstatus = METH_GT_HET;
    } else if (methcnt >= nonmethcnt) {
      (*chrmethmapIter).second.heterstatus = METH_GT_HOM_MOD;
    } else {
      (*chrmethmapIter).second.heterstatus = METH_GT_HOM_UNMOD;
    }
  }
}

std::set<int> MethBamParser::applyCpGStrandPairGenotype() {
  std::set<int> positionPairs;

  for (auto iter = chrMethMap->begin(); iter != chrMethMap->end(); iter++) {
    if (iter->second.strand == 0 &&
        iter->second.variantType == VariantType::MOD) {
      int currPos = iter->first;
      int nextPos = currPos + 1;

      auto nextIter = chrMethMap->find(nextPos);
      if (nextIter != chrMethMap->end() && nextIter->second.strand == 1 &&
          nextIter->second.variantType == VariantType::MOD) {
        float totalMethCnt =
            iter->second.methreadcnt + nextIter->second.methreadcnt;
        float totalNonMethCnt =
            iter->second.canonreadcnt + nextIter->second.canonreadcnt;
        float totalDepth = iter->second.depth + nextIter->second.depth;
        float totalNoiseCnt = totalDepth - totalMethCnt - totalNonMethCnt;

        if (std::max(totalMethCnt, totalNonMethCnt) == 0) {
          continue;
        }

        float combinedHeterRatio = std::min(totalMethCnt, totalNonMethCnt) /
                                   std::max(totalMethCnt, totalNonMethCnt);
        float combinedNoiseRatio = totalNoiseCnt / totalDepth;

        uint8_t combinedStatus;
        if (combinedHeterRatio >= params->heterRatio &&
            combinedNoiseRatio <= params->noiseRatio) {
          combinedStatus = METH_GT_HET;
          positionPairs.insert(currPos);
        } else if (totalMethCnt >= totalNonMethCnt) {
          combinedStatus = METH_GT_HOM_MOD;
        } else {
          combinedStatus = METH_GT_HOM_UNMOD;
        }
        iter->second.heterstatus = combinedStatus;
        nextIter->second.heterstatus = combinedStatus;
      }
    }
  }

  return positionPairs;
}

void MethBamParser::filterModReadVariants(
    const std::set<int> &positionPairs,
    std::vector<ModReadVariant> &readVariantVec,
    std::vector<ModReadVariant> &modReadVariantVec) {
  for (auto &read : readVariantVec) {
    ModReadVariant newRead;
    newRead.read_name = std::move(read.read_name);
    newRead.reference_start = read.reference_start;
    newRead.is_reverse = read.is_reverse;

    for (auto &variant : read.variantVec) {
      int pos = variant.position;
      if (variant.type == VariantType::MOD) {
        auto methPosIter = chrMethMap->find(pos);
        if (methPosIter == chrMethMap->end()) {
          continue;
        }
        if (methPosIter->second.strand == 0) {
          if (positionPairs.count(pos)) {
            newRead.variantVec.emplace_back(pos, variant.allele,
                                            variant.quality, VariantType::MOD);
          }
        } else if (methPosIter->second.strand == 1) {
          // normalize reverse-strand position to forward-strand CpG coordinate
          if (positionPairs.count(pos - 1)) {
            newRead.variantVec.emplace_back(pos - 1, variant.allele,
                                            variant.quality, VariantType::MOD);
          }
        }
      } else if (variant.type == VariantType::SNP) {
        newRead.variantVec.emplace_back(variant);
      }
    }
    // the read is not needed again
    std::vector<Variant>().swap(read.variantVec);
    if (!newRead.variantVec.empty()) {
      modReadVariantVec.push_back(newRead);
    }
    newRead.variantVec.clear();
    newRead.variantVec.shrink_to_fit();
  }
}

void MethBamParser::judgeMethGenotype(
    std::string chrName, std::vector<ModReadVariant> &readVariantVec,
    std::vector<ModReadVariant> &modReadVariantVec) {
  computeSinglePositionGenotype();
  std::set<int> positionPairs = applyCpGStrandPairGenotype();
  filterModReadVariants(positionPairs, readVariantVec, modReadVariantVec);
}

void MethBamParser::dumpMethMap(const std::string &chrName,
                                std::ofstream &out) const {
  for (const auto &entry : *chrMethMap) {
    out << chrName << "\t" << entry.first << "\t"
        << entry.second.methreadcnt << "\t" << entry.second.canonreadcnt
        << "\t" << entry.second.noisereadcnt << "\t"
        << static_cast<int>(entry.second.variantType) << "\t"
        << int(entry.second.strand) << "\n";
  }
}

void MethBamParser::dumpReadStartEnd(const std::string &chrName,
                                     std::ofstream &out) const {
  for (const auto &entry : *readStartEndMap) {
    out << chrName << "\t" << entry.first << "\t" << entry.second.first
        << "\t" << entry.second.second << "\n";
  }
}

void MethBamParser::dumpMethGenoMap(const std::string &chrName,
                                    std::ofstream &out) const {
  for (const auto &entry : *chrMethMap) {
    out << chrName
        << "\t" << entry.first
        << "\t" << methGenotypeString(entry.second.heterstatus)
        << "\n";
  }
}

void MethBamParser::calculateDepth() {
  MethPosTable::iterator methIter = chrMethMap->begin();
  std::pair<int, int> currdepth = std::make_pair(0, 0);

  for (auto ReadIter = readStartEndMap->begin();
       ReadIter != readStartEndMap->end(); ReadIter++) {

    std::map<int, std::pair<int, int>>::iterator nextReadIter =
        std::next(ReadIter, 1);
    if (methIter == chrMethMap->end()) {
      break;
    }
    if (nextReadIter == readStartEndMap->end()) {
      break;
    }
    currdepth.first += (*ReadIter).second.first;
    currdepth.second += (*ReadIter).second.second;

    while (methIter != chrMethMap->end() &&
           (*methIter).first >= (*ReadIter).first &&
           (*methIter).first < (*nextReadIter).first) {

      // strand +
      if ((*methIter).second.strand == 0) {
        (*methIter).second.depth = currdepth.first;
      }
      // strand -
      else if ((*methIter).second.strand == 1) {
        (*methIter).second.depth = currdepth.second;
      }

      methIter++;
    }
  }

  readStartEndMap->clear();
}

MethylationGraph::MethylationGraph(ModCallParameters &in_params) {
  params = &in_params;
  edgeList = new std::map<int, VariantEdge *>;
  forwardModNode = new std::map<int, ReadBaseMap *>;
  reverseModNode = new std::map<int, ReadBaseMap *>;
}

MethylationGraph::~MethylationGraph() {}

void MethylationGraph::addEdge(std::vector<ModReadVariant> &in_readVariant,
                               std::string chrName) {
  readVariant = &in_readVariant;
  buildNodeInfo(in_readVariant);
  int readCount = 0;
  int vectorSize = 0;
  // Reads come by start, and a read's positions are at least its start - 1
  // (a reverse-strand CpG call is moved one base back), so the edges of the
  // positions before that get no more connections: cut their tables to size.
  int finished = INT_MIN;
  // iter all read
  for (std::vector<ModReadVariant>::iterator readIter = in_readVariant.begin();
       readIter != in_readVariant.end(); readIter++) {
    vectorSize += (*readIter).variantVec.size();
    readCount++;
    const int readFirst = readIter->reference_start - 1;
    if (readFirst > finished) {
      for (auto it = edgeList->lower_bound(finished);
           it != edgeList->end() && it->first < readFirst; ++it) {
        it->second->ref->shrinkToFit();
        it->second->alt->shrinkToFit();
      }
      finished = readFirst;
    }

    for (auto variant1Iter = (*readIter).variantVec.begin();
         variant1Iter != (*readIter).variantVec.end(); ++variant1Iter) {
      auto variant2Iter = std::next(variant1Iter);
      int searchCount = 0;
      // the edges of variant1, found or created when first needed
      VariantEdge *edge = nullptr;
      while (variant2Iter != (*readIter).variantVec.end() && searchCount < 50) {
        if (!(variant1Iter->type == VariantType::SNP &&
              variant2Iter->type == VariantType::SNP)) {

          if (edge == nullptr) {
            int pos = variant1Iter->position;
            auto edgeIter = edgeList->lower_bound(pos);
            if (edgeIter == edgeList->end() || edgeIter->first != pos) {
              edgeIter = edgeList->emplace_hint(edgeIter, pos, new VariantEdge(pos));
            }
            edge = edgeIter->second;
          }

          if (variant1Iter->allele == 0) {
            edge->ref->addSubEdge(variant1Iter->quality, *variant2Iter,
                                  readIter->read_name, 0, 1);
          } else if (variant1Iter->allele == 1) {
            edge->alt->addSubEdge(variant1Iter->quality, *variant2Iter,
                                  readIter->read_name, 0, 1);
          }
        }
        ++searchCount;
        ++variant2Iter;
      }
    }
  }
}

void MethylationGraph::buildNodeInfo(const std::vector<ModReadVariant> &reads) {
  // rank the read names; equal names share a rank
  std::vector<uint32_t> order(reads.size());
  for (uint32_t i = 0; i < order.size(); i++) {
    order[i] = i;
  }
  std::sort(order.begin(), order.end(), [&reads](uint32_t a, uint32_t b) {
    return reads[a].read_name < reads[b].read_name;
  });
  std::vector<uint32_t> nameRank(reads.size());
  uint32_t rank = 0;
  for (size_t i = 0; i < order.size(); i++) {
    if (i > 0 && reads[order[i - 1]].read_name != reads[order[i]].read_name) {
      rank++;
    }
    nameRank[order[i]] = rank;
  }

  // one record per (read, variant), in the order they were seen
  struct Record {
    int position;
    uint32_t rank;
    uint64_t seen;
    int type;
  };
  std::vector<Record> records;
  uint64_t seen = 0;
  for (size_t r = 0; r < reads.size(); r++) {
    for (const auto &variant : reads[r].variantVec) {
      records.push_back({variant.position, nameRank[r], seen++, variant.type});
    }
  }
  std::sort(records.begin(), records.end(),
            [](const Record &a, const Record &b) {
              if (a.position != b.position)
                return a.position < b.position;
              if (a.rank != b.rank)
                return a.rank < b.rank;
              return a.seen < b.seen;
            });

  nodeInfo.clear();
  for (size_t i = 0; i < records.size();) {
    const int position = records[i].position;
    NodeSummary summary = {0, -1};
    size_t j = i;
    while (j < records.size() && records[j].position == position) {
      // the last record of each name is the one a map keyed by name keeps
      size_t last = j;
      while (last + 1 < records.size() &&
             records[last + 1].position == position &&
             records[last + 1].rank == records[j].rank) {
        last++;
      }
      if (summary.readCount == 0) {
        summary.type = records[last].type;
      }
      summary.readCount++;
      j = last + 1;
    }
    nodeInfo.emplace_back(position, summary);
    i = j;
  }
}

MethylationGraph::NodeList::const_iterator
MethylationGraph::findNode(int position) const {
  auto it = std::lower_bound(
      nodeInfo.begin(), nodeInfo.end(), position,
      [](const std::pair<int, NodeSummary> &node, int pos) {
        return node.first < pos;
      });
  return (it != nodeInfo.end() && it->first == position) ? it : nodeInfo.end();
}

int MethylationGraph::nodeReadCount(int position) const {
  auto it = findNode(position);
  return it == nodeInfo.end() ? 0 : it->second.readCount;
}

void MethylationGraph::connectResults(std::string chrName,
                                      std::vector<int> &passPosition,
                                      bool hasValidSnpData) {
  std::set<int> strongMethylationPoints;
  std::set<int> weakMethylationPoints;
  std::set<int> addedPositions;
  std::vector<int> prepassPosition;

  if (!hasValidSnpData) {
    collectAllModPoints(strongMethylationPoints);
  } else {
    collectStrongPoints(strongMethylationPoints, weakMethylationPoints,
                        prepassPosition);
  }

  expandStrongPoints(strongMethylationPoints, prepassPosition,
                     weakMethylationPoints, addedPositions, hasValidSnpData);
  iterateWeakPoints(weakMethylationPoints, addedPositions, prepassPosition);
  filterByNeighborConnection(prepassPosition, passPosition);
}

float MethylationGraph::computeMinConnection(int pos1, int pos2) const {
  return std::max((size_t(nodeReadCount(pos1)) + size_t(nodeReadCount(pos2))) / 4.0,
                  6.0);
}

double MethylationGraph::computeMajorRatio(std::pair<int, int> counts) const {
  return (double)std::max(counts.first, counts.second) /
         (double)(counts.first + counts.second);
}

bool MethylationGraph::isGoodConnection(std::pair<int, int> counts,
                                        float minConn) const {
  int total = counts.first + counts.second;
  return computeMajorRatio(counts) >= params->connectConfidence &&
         total > minConn;
}

void MethylationGraph::collectAllModPoints(std::set<int> &strongPoints) {
  for (auto nodeIter = nodeInfo.begin(); nodeIter != nodeInfo.end();
       ++nodeIter) {
    if (checkVariantType(nodeIter->first) == VariantType::MOD) {
      strongPoints.insert(nodeIter->first);
    }
  }
}

void MethylationGraph::collectStrongPoints(std::set<int> &strongPoints,
                                           std::set<int> &weakPoints,
                                           std::vector<int> &prepass) {
  // positions that reached a SNP (membership only)
  std::set<int> hasConnect;

  for (auto nodeIter = nodeInfo.begin(); nodeIter != nodeInfo.end();
       ++nodeIter) {
    int currPos = nodeIter->first;
    auto nextNodeIter = std::next(nodeIter, 1);
    int searchCount = 0;
    if (nextNodeIter == nodeInfo.end()) {
      break;
    }

    auto edgeIter = edgeList->find(currPos);
    if (edgeIter == edgeList->end())
      continue;

    if (checkVariantType(currPos) == VariantType::MOD) {
      auto searchNodeIter = nextNodeIter;
      while (searchNodeIter != nodeInfo.end() &&
             searchCount < params->connectAdjacent) {
        std::pair<int, int> tmp =
            edgeIter->second->findNumberOfRead(searchNodeIter->first);
        int totalConnectReads = tmp.first + tmp.second;
        float minimumConnection =
            computeMinConnection(currPos, searchNodeIter->first);
        if (totalConnectReads <= minimumConnection) {
          break;
        }
        if (checkVariantType(searchNodeIter->first) == VariantType::SNP) {
          hasConnect.insert(currPos);
          if (isGoodConnection(tmp, minimumConnection) &&
              strongPoints.count(currPos) == 0) {
            strongPoints.insert(currPos);
            break;
          }
        }
        ++searchNodeIter;
        ++searchCount;
      }
      if (hasConnect.count(currPos) == 0) {
        weakPoints.insert(currPos);
      }
    } else if (checkVariantType(currPos) == VariantType::SNP) {
      auto searchNodeIter = nextNodeIter;
      prepass.push_back(currPos);
      while (searchNodeIter != nodeInfo.end()) {
        std::pair<int, int> tmp =
            edgeIter->second->findNumberOfRead(searchNodeIter->first);
        int totalConnectReads = tmp.first + tmp.second;
        float minimumConnection =
            computeMinConnection(currPos, searchNodeIter->first);
        if (totalConnectReads <= minimumConnection) {
          break;
        }
        if (checkVariantType(searchNodeIter->first) == VariantType::MOD) {
          hasConnect.insert(searchNodeIter->first);
          // the CpG that passed the linkage test is the one being searched,
          // not the node right after the SNP
          if (isGoodConnection(tmp, minimumConnection) &&
              strongPoints.count(searchNodeIter->first) == 0) {
            strongPoints.insert(searchNodeIter->first);
          }
        }
        ++searchNodeIter;
        ++searchCount;
      }
    }
  }
}

void MethylationGraph::expandStrongPoints(const std::set<int> &strongPoints,
                                          std::vector<int> &prepass,
                                          std::set<int> &weakPoints,
                                          std::set<int> &addedPositions,
                                          bool hasValidSnpData) {
  for (auto it1 = strongPoints.begin(); it1 != strongPoints.end(); ++it1) {
    int pos1 = *it1;
    auto it2 = std::next(it1, 1);
    auto searchNodeIter = it2;
    int searchCount = 0;
    auto edgeIter = edgeList->find(pos1);
    if (edgeIter == edgeList->end())
      continue;

    while (searchNodeIter != strongPoints.end() &&
           searchCount < params->connectAdjacent) {
      int pos2 = *searchNodeIter;
      std::pair<int, int> tmp = edgeIter->second->findNumberOfRead(pos2);
      int totalConnectReads = tmp.first + tmp.second;
      float minimumConnection = computeMinConnection(pos1, pos2);

      if (totalConnectReads <= minimumConnection) {
        break;
      }

      if (isGoodConnection(tmp, minimumConnection)) {
        if (addedPositions.count(pos1) == 0) {
          prepass.push_back(pos1);
          addedPositions.insert(pos1);
          // Only add positions to weakMethylationPoints if there is valid SNP
          // data (for third pass)
          if (hasValidSnpData) {
            weakPoints.insert(pos1);
          }
        }
        if (addedPositions.count(pos2) == 0) {
          prepass.push_back(pos2);
          addedPositions.insert(pos2);
          // Only add positions to weakMethylationPoints if there is valid SNP
          // data (for third pass)
          if (hasValidSnpData) {
            weakPoints.insert(pos2);
          }
        }
      }
      ++searchNodeIter;
      ++searchCount;
    }
  }
}

void MethylationGraph::iterateWeakPoints(std::set<int> &weakPoints,
                                         std::set<int> &addedPositions,
                                         std::vector<int> &prepass) {
  std::set<int> weakPoints2;
  std::set<int> addedPositions2;
  // the positions in prepass, for membership tests
  std::set<int> inPrepass(prepass.begin(), prepass.end());

  // third pass: evaluate connections between weak methylation points
  for (int i = 0; i < params->iterCount; i++) {
    // Use alternating sets for each iteration
    auto &currentWeakPoints = (i % 2 == 0) ? weakPoints : weakPoints2;
    auto &nextWeakPoints = (i % 2 == 0) ? weakPoints2 : weakPoints;
    auto &currentAddedPositions =
        (i % 2 == 0) ? addedPositions : addedPositions2;
    auto &nextAddedPositions = (i % 2 == 0) ? addedPositions2 : addedPositions;

    // Clear the target set for this iteration
    nextWeakPoints.clear();
    nextAddedPositions.clear();

    for (auto it1 = currentWeakPoints.begin(); it1 != currentWeakPoints.end();
         ++it1) {
      int currPos = *it1;
      auto nextIter = it1;
      int nextSearchCount = 0;
      bool isAdded = false;
      auto edgeIter = edgeList->find(currPos);
      if (edgeIter == edgeList->end())
        continue;
      while (++nextIter != currentWeakPoints.end() &&
             nextSearchCount < params->connectAdjacent) {
        int nextPos = *nextIter;
        if (currentAddedPositions.count(nextPos) == 0 &&
            currentAddedPositions.count(currPos) == 0) {
          ++nextSearchCount;
          continue;
        }
        isAdded = true;
        std::pair<int, int> tmp = edgeIter->second->findNumberOfRead(nextPos);
        int totalConnectReads = tmp.first + tmp.second;
        float minimumConnection = computeMinConnection(currPos, nextPos);
        if (totalConnectReads <= minimumConnection) {
          break;
        }
        if (isGoodConnection(tmp, minimumConnection)) {
          if (inPrepass.insert(currPos).second) {
            prepass.push_back(currPos);
            nextWeakPoints.insert(currPos);
            nextAddedPositions.insert(currPos);
          }
          if (inPrepass.insert(nextPos).second) {
            prepass.push_back(nextPos);
            nextWeakPoints.insert(nextPos);
            nextAddedPositions.insert(nextPos);
          }
        }
        ++nextSearchCount;
      }
      if (!isAdded) {
        nextWeakPoints.insert(currPos);
      }
    }
  }
}

void MethylationGraph::filterByNeighborConnection(
    std::vector<int> &prepass, std::vector<int> &passPosition) {
  // Ensure passPosition is sorted by position
  std::sort(prepass.begin(), prepass.end());
  // Fourth step: Filter positions that do not have good connections to both
  // neighbors
  for (size_t i = 0; i < prepass.size(); ++i) {
    int pos = prepass[i];
    bool hasGoodPrevConnection = false;
    bool hasGoodNextConnection = false;
    if (findNode(pos) != nodeInfo.end()) {
      if (checkVariantType(pos) == VariantType::SNP) {
        continue;
      }
    }

    // Check connection with previous position
    if (i > 0) {
      int prevPos = prepass[i - 1];
      auto edgeIter = edgeList->find(prevPos);
      if (edgeIter == edgeList->end()) {
        hasGoodPrevConnection = true;
        continue;
      }
      std::pair<int, int> tmp = edgeIter->second->findNumberOfRead(pos);
      int totalConnectReads = tmp.first + tmp.second;
      double majorRatio = computeMajorRatio(tmp);
      if (totalConnectReads != 0) {

        if (majorRatio >= params->connectConfidence && totalConnectReads >= 6) {
          hasGoodPrevConnection = true;
        }
      }
    }

    // Check connection with next position
    if (i < prepass.size() - 1 && hasGoodPrevConnection) {
      int nextPos = prepass[i + 1];
      auto edgeIter = edgeList->find(pos);
      if (edgeIter == edgeList->end()) {
        hasGoodNextConnection = true;
        continue;
      }
      std::pair<int, int> tmp = edgeIter->second->findNumberOfRead(nextPos);
      int totalConnectReads = tmp.first + tmp.second;
      double majorRatio = computeMajorRatio(tmp);
      if (totalConnectReads != 0) {
        if (majorRatio >= params->connectConfidence && totalConnectReads >= 6) {
          hasGoodNextConnection = true;
        }
      }
    }

    // Only keep positions with good connections to both neighbors (or edge
    // positions)
    if (hasGoodNextConnection || i == 0 || i == prepass.size() - 1) {
      passPosition.push_back(pos);
    }
  }
  prepass.clear();
}

int MethylationGraph::checkVariantType(int position) {
  // the type recorded by the read whose name sorts first
  auto nodeIter = findNode(position);
  if (nodeIter != nodeInfo.end()) {
    switch (nodeIter->second.type) {
    case VariantType::MOD:
    case VariantType::SNP:
    case VariantType::INDEL:
    case VariantType::SV:
      return nodeIter->second.type;
    default:
      return -1; // Return -1 if no variant type is found
    }
  }
  return -1; // Return -1 if the position is not in the nodeInfo
}

void MethylationGraph::destroy() {

  for (auto edgeIter = edgeList->begin(); edgeIter != edgeList->end();
       edgeIter++) {
    edgeIter->second->ref->destroy();
    edgeIter->second->alt->destroy();
    delete edgeIter->second->ref;
    delete edgeIter->second->alt;
    delete edgeIter->second;
  }

  for (auto nodeIter = forwardModNode->begin();
       nodeIter != forwardModNode->end(); nodeIter++) {
    delete nodeIter->second;
  }

  for (auto nodeIter = reverseModNode->begin();
       nodeIter != reverseModNode->end(); nodeIter++) {
    delete nodeIter->second;
  }

  NodeList().swap(nodeInfo);
  delete edgeList;
}

MethSnpParser::MethSnpParser(ModCallParameters &in_params)
    : hasSnpData(false) {
  chrVariant = new std::map<std::string, std::map<int, SnpVariant>>;
  params = &in_params;

  if (params->snpFile.empty()) {
    std::cerr << "No SNP file provided, running without SNP variants.";
    return;
  }

  hasSnpData = loadSNPVCF();
}

bool MethSnpParser::loadSNPVCF() {
  htsFile *inf = bcf_open(params->snpFile.c_str(), "r");
  if (inf == nullptr) {
    std::cerr << "Warning: Could not open SNP file " << params->snpFile
              << ", running without SNP variants.";
    return false;
  }

  bcf_hdr_t *hdr = bcf_hdr_read(inf);
  if (hdr == nullptr) {
    std::cerr << "Warning: Could not read SNP file header, running without SNP "
                 "variants.";
    bcf_close(inf);
    return false;
  }

  int nseq = 0;
  const char **seqnames = bcf_hdr_seqnames(hdr, &nseq);

  std::string allSmples = "-";
  int is_file = bcf_hdr_set_samples(hdr, allSmples.c_str(), 0);
  if (is_file != 0) {
    std::cout << "error or a positive integer if the list contains samples not "
                 "present in the VCF header\n";
  }

  bcf1_t *rec = bcf_init();
  int ngt_arr = 0;
  int ngt = 0;
  int *gt = NULL;

  while (bcf_read(inf, hdr, rec) == 0) {
    if (bcf_is_snp(rec)) {
      ngt = bcf_get_format_int32(hdr, rec, "GT", &gt, &ngt_arr);

      if (ngt < 0) {
        std::cerr << "pos " << rec->pos << " missing GT value" << "\n";
        exit(1);
      }

      if ((gt[0] == 2 && gt[1] == 4) || // 0/1
          (gt[0] == 4 && gt[1] == 2) || // 1/0
          (gt[0] == 2 && gt[1] == 5) || // 0|1
          (gt[0] == 4 && gt[1] == 3)    // 1|0
      ) {
        std::string chr = seqnames[rec->rid];
        int variantPos = rec->pos;
        SnpVariant tmp;
        tmp.Ref = rec->d.allele[0];
        tmp.Alt = rec->d.allele[1];

        if (rec->d.allele[1][2] != '\0') {
          continue;
        }

        (*chrVariant)[chr][variantPos] = tmp;
      }
    }
  }

  if (gt)
    free(gt);
  bcf_destroy(rec);
  bcf_hdr_destroy(hdr);
  bcf_close(inf);

  std::cerr << "Successfully loaded SNP variants from " << params->snpFile
            << "\n";
  return true;
}

void MethSnpParser::parserProcess(std::string &input) {}

MethSnpParser::~MethSnpParser() { delete chrVariant; }

bool MethSnpParser::hasValidSnpData() const { return hasSnpData; }

void MethSnpParser::writeDataLine(const std::string &input,
                                  std::ostream &resultVcf,
                                  PhasingResult &phasingResult) {
  std::istringstream iss(input);
  std::vector<std::string> fields((std::istream_iterator<std::string>(iss)),
                                  std::istream_iterator<std::string>());

  if (fields.size() == 0)
    return;

  int pos = std::stoi(fields[1]);
  int posIdx = pos - 1;
  std::string key = fields[0] + "_" + std::to_string(posIdx);

  PhasingResult::iterator psElementIter = phasingResult.find(key);

  // PS flag already exist, erase PS info
  if (fields[8].find("PS") != std::string::npos) {
    std::string format_before_ps_erase = fields[8];
    int ps_pos = fields[8].find("PS");

    // erase PS flag
    if (fields[8].find(":", ps_pos + 1) != std::string::npos) {
      fields[8].erase(ps_pos, 3);
    } else {
      fields[8].erase(ps_pos - 1, 3);
    }

    int ps_start = findFieldValueStart(format_before_ps_erase, fields[9], "PS");

    // erase PS value
    if (fields[9].find(":", ps_start + 1) != std::string::npos) {
      int ps_end_pos = fields[9].find(":", ps_start + 1);
      fields[9].erase(ps_start, ps_end_pos - ps_start + 1);
    } else {
      fields[9].erase(ps_start - 1, fields[9].length() - ps_start + 1);
    }
  }

  // reset GT flag
  if (fields[8].find("GT") != std::string::npos) {
    int modify_start = findFieldValueStart(fields[8], fields[9], "GT");
    if (fields[9][modify_start + 1] == '|') {
      if (fields[9][modify_start] > fields[9][modify_start + 2]) {
        fields[9][modify_start + 1] = fields[9][modify_start];
        fields[9][modify_start] = fields[9][modify_start + 2];
        fields[9][modify_start + 2] = fields[9][modify_start + 1];
      }
      fields[9][modify_start + 1] = '/';
    }
  }

  // Check if the variant is extracted from this VCF
  auto posIter = (*chrVariant)[fields[0]].find(posIdx);

  // this pos is phased
  if (psElementIter != phasingResult.end() &&
      posIter != (*chrVariant)[fields[0]].end()) {
    fields[8] = fields[8] + ":PS";
    fields[9] = fields[9] + ":" + std::to_string((*psElementIter).second.block);

    int modify_start = findFieldValueStart(fields[8], fields[9], "GT");
    fields[9][modify_start] = (*psElementIter).second.RAstatus[0];
    fields[9][modify_start + 1] = '|';
    fields[9][modify_start + 2] = (*psElementIter).second.RAstatus[2];
  } else {
    fields[8] = fields[8] + ":PS";
    fields[9] = fields[9] + ":.";
  }

  for (std::vector<std::string>::iterator fieldIter = fields.begin();
       fieldIter != fields.end(); ++fieldIter) {
    if (fieldIter != fields.begin())
      resultVcf << "\t";
    resultVcf << (*fieldIter);
  }
  resultVcf << "\n";
}

std::map<int, SnpVariant>
MethSnpParser::getVariants_markindel(std::string chrName,
                                     const std::string &ref) {
  std::map<int, SnpVariant> targetVariants;
  std::map<std::string, std::map<int, SnpVariant>>::iterator chrIter =
      chrVariant->find(chrName);

  if (chrIter != chrVariant->end()) {
    for (auto innerIter = chrIter->second.begin();
         innerIter != chrIter->second.end(); ++innerIter) {
      innerIter->second.is_danger = isDangerIndel(
          innerIter->first, ref, innerIter->second.Ref.length(),
          innerIter->second.Alt.length());
      innerIter->second.homopolymer = homopolymerLength(innerIter->first, ref);
    }
    targetVariants = chrIter->second;
  }

  return targetVariants;
}

void MethSnpParser::writeResult(PhasingResult phasingResult) {
  dispatchWriteResult(params->snpFile, params->resultPrefix + ".vcf",
                      phasingResult);
}
