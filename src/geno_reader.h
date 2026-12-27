#ifndef GENO_READER_H_
#define GENO_READER_H_

#include <cstddef>
#include <string>
#include <vector>

/*
Hard-call genotype reader for PLINK 1 BED and PLINK 2 PGEN files, based on pgenlib.
Genotypes are coded as the number of A2 (BED) or REF (PGEN) alleles: 0, 1, 2.
Missing genotypes are coded as GENO_MISSING.
*/
const signed char GENO_MISSING = 3;

class GenoReader {
public:
	GenoReader(const std::string& geno_file, const size_t variant_num, const std::vector<bool>& bindi, const int num_threads);
	~GenoReader();
	// Read variants[start], ..., variants[start+num-1] into the columns of out (column-major, one row per retained individual).
	void read(const std::vector<unsigned>& variants, const size_t start, const int num, signed char* out);
private:
	struct Impl;
	Impl* impl;
	GenoReader(const GenoReader&);
	GenoReader& operator=(const GenoReader&);
};

#endif // GENO_READER_H_
