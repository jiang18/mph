#include "geno_reader.h"

#include <cstdint>
#include <cstring>
#include <omp.h>

#include "pgenlib/pgenlib_read.h"

using namespace plink2;

struct ThreadReader {
	PgenReader pgr;
	unsigned char* pgr_alloc;
	uintptr_t* genovec;
	PgrSampleSubsetIndex pssi;
};

struct GenoReader::Impl {
	std::string file;
	uint32_t keep_num;
	PgenFileInfo pgfi;
	unsigned char* pgfi_alloc;
	uintptr_t* nonref_flags;
	uintptr_t* sample_include;
	uint32_t* cumulative_popcounts;
	std::vector<ThreadReader*> readers;
	signed char lookup[256][4];

	Impl() : pgfi_alloc(nullptr), nonref_flags(nullptr), sample_include(nullptr), cumulative_popcounts(nullptr) {
		PreinitPgfi(&pgfi);
	}
	~Impl() {
		PglErr err = kPglRetSuccess;
		for(size_t i=0; i<readers.size(); ++i) {
			CleanupPgr(&readers[i]->pgr, &err);
			aligned_free_cond(readers[i]->pgr_alloc);
			aligned_free_cond(readers[i]->genovec);
			delete readers[i];
		}
		CleanupPgfi(&pgfi, &err);
		aligned_free_cond(pgfi_alloc);
		aligned_free_cond(nonref_flags);
		aligned_free_cond(sample_include);
		aligned_free_cond(cumulative_popcounts);
	}
	void check(const PglErr err, const char* msg) {
		if(err == kPglRetSuccess) return;
		if(err == kPglRetNomem) throw("\nError: out of memory when opening [" + file + "].\n");
		const bool is_bed = file.size() > 4 && file.compare(file.size()-4, 4, ".bed") == 0;
		throw("\nError: problem with [" + file + "]. Has the " + (is_bed ? "FAM/BIM" : "PSAM/PVAR") + " file been changed?\nMessage from pgenlib: " + msg);
	}
};

template <typename T> static T* alloc_cachelines(const uintptr_t bytes) {
	void* ptr = nullptr;
	if(cachealigned_malloc(bytes + kCacheline, &ptr)) throw("\nError: out of memory when reading genotypes.\n");
	memset(ptr, 0, bytes + kCacheline);
	return static_cast<T*>(ptr);
}

GenoReader::GenoReader(const std::string& geno_file, const size_t variant_num, const std::vector<bool>& bindi, const int num_threads)
{
	impl = new Impl;
	try {
		impl->file = geno_file;
		const uint32_t raw_sample_ct = bindi.size();
		char errstr[kPglErrstrBufBlen];
		errstr[0] = '\0';
		PgenHeaderCtrl header_ctrl;
		uintptr_t pgfi_cachelines = 0, pgr_cachelines = 0;
		uint32_t max_vrec_width = 0;
		impl->check(PgfiInitPhase1(geno_file.c_str(), nullptr, variant_num, raw_sample_ct, &header_ctrl, &impl->pgfi, &pgfi_cachelines, errstr), errstr);
		impl->pgfi_alloc = alloc_cachelines<unsigned char>(pgfi_cachelines * kCacheline);
		if((header_ctrl & 192) == 192) {
			impl->nonref_flags = alloc_cachelines<uintptr_t>(BitCtToWordCt(variant_num) * sizeof(uintptr_t));
			impl->pgfi.nonref_flags = impl->nonref_flags;
		}
		impl->check(PgfiInitPhase2(header_ctrl, 0, 0, 0, 0, variant_num, &max_vrec_width, &impl->pgfi, impl->pgfi_alloc, &pgr_cachelines, errstr), errstr);

		// individuals to retain
		const uint32_t word_ct = BitCtToWordCt(raw_sample_ct);
		impl->sample_include = alloc_cachelines<uintptr_t>(word_ct * sizeof(uintptr_t));
		impl->cumulative_popcounts = alloc_cachelines<uint32_t>(word_ct * sizeof(uint32_t));
		impl->keep_num = 0;
		for(uint32_t i=0; i<raw_sample_ct; ++i) {
			if(!bindi[i]) continue;
			SetBit(i, impl->sample_include);
			++ impl->keep_num;
		}
		FillCumulativePopcounts(impl->sample_include, word_ct, impl->cumulative_popcounts);

		// one reader per thread
		for(int t=0; t<num_threads; ++t) {
			ThreadReader* rd = new ThreadReader;
			PreinitPgr(&rd->pgr);
			rd->pgr_alloc = nullptr;
			rd->genovec = nullptr;
			impl->readers.push_back(rd);
			rd->pgr_alloc = alloc_cachelines<unsigned char>(pgr_cachelines * kCacheline);
			rd->genovec = alloc_cachelines<uintptr_t>(static_cast<uintptr_t>(NypCtToVecCt(raw_sample_ct)) * kBytesPerVec);
			impl->check(PgrInit(geno_file.c_str(), max_vrec_width, &impl->pgfi, &rd->pgr, rd->pgr_alloc), "");
			PgrSetSampleSubsetIndex(impl->cumulative_popcounts, &rd->pgr, &rd->pssi);
		}

		// pgenlib counts A1 (BED) or ALT (PGEN) alleles, with 3 for missing. One byte has four genotypes.
		const signed char code[4] = {2, 1, 0, GENO_MISSING};
		for(int b=0; b<256; ++b)
			for(int k=0; k<4; ++k)
				impl->lookup[b][k] = code[(b >> (2*k)) & 3];
	} catch(...) {
		delete impl;
		throw;
	}
}

GenoReader::~GenoReader() { delete impl; }

void GenoReader::read(const std::vector<unsigned>& variants, const size_t start, const int num, signed char* out)
{
	const size_t n = impl->keep_num;
	const size_t full_bytes = n / 4;
	const size_t rest = n % 4;
	bool failed = false;
	#pragma omp parallel num_threads(impl->readers.size())
	{
		ThreadReader* rd = impl->readers[omp_get_thread_num()];
		const unsigned char* packed = reinterpret_cast<const unsigned char*>(rd->genovec);
		// Consecutive variants go to the same thread because a PGEN record may depend on an earlier one.
		#pragma omp for schedule(static)
		for(int j=0; j<num; ++j) {
			if(PgrGet(impl->sample_include, rd->pssi, impl->keep_num, variants[start+j], &rd->pgr, rd->genovec) != kPglRetSuccess) {
				#pragma omp atomic write
				failed = true;
				continue;
			}
			signed char* col = out + n*j;
			for(size_t b=0; b<full_bytes; ++b) memcpy(col + 4*b, impl->lookup[packed[b]], 4);
			if(rest) memcpy(col + 4*full_bytes, impl->lookup[packed[full_bytes]], rest);
		}
	}
	if(failed) throw("\nError: failed to read genotypes from [" + impl->file + "]. The file may be corrupted.\n");
}
