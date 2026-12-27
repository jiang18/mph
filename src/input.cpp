#include <set>
#include "mph.h"
#include "snphwe.h"
#include "geno_reader.h"

const float default_marker_effvar_weight = 1.0;
const float default_error_variance_weight = 1.0;
const char delimiter = ',';

void calc_hwep_geno012(const Ref<MatrixXc>& geno, const int midp, Ref<VectorXd> hwep)
{
	#pragma omp parallel for
	for(int i=0; i<geno.cols(); ++i) {
		int n0 = (geno.col(i).array() == 0).count();
		int n1 = (geno.col(i).array() == 1).count();
		int n2 = (geno.col(i).array() == 2).count();

		hwep(i) = SNPHWE2(n1, n0, n2, midp);
	}
}

void count_missing(const Ref<MatrixXc>& geno, MissingCount& missing)
{
	long long calls = 0;
	int variants = 0;
	#pragma omp parallel for reduction(+:calls,variants)
	for(int i=0; i<geno.cols(); ++i) {
		int n = (geno.col(i).array() == GENO_MISSING).count();
		calls += n;
		variants += (n > 0);
	}
	missing.calls += calls;
	missing.variants += variants;
}

/*
Read IDs from PLINK .fam/.bim files (no header; ID in column 2) or .psam/.pvar files (header line with a column named IID/ID).
As in PLINK 2, a .psam/.pvar file without a header line is treated as a .fam/.bim file.
*/
class PlinkIdReader {
public:
	PlinkIdReader(const std::string& filename, const std::string& id_name) : file(filename), id_col(1), alt_col(-1), pending(false)
	{
		ifs.open(file);
		if(!ifs.is_open()) {
			std::cout<<"Error: cannot open "<<file<<std::endl;
			exit(1);
		}
		const std::string ext = file.substr(file.rfind('.'));
		if(ext != ".psam" && ext != ".pvar") return;
		while(std::getline(ifs, line)) {
			if(line.compare(0, 2, "##") == 0) continue;
			if(line.empty() || line[0] != '#') {
				pending = true;
				return;
			}
			std::stringstream ss(line.substr(1));
			std::string token;
			id_col = -1;
			for(int i=0; ss >> token; ++i) {
				if(token == id_name) id_col = i;
				else if(token == "ALT") alt_col = i;
			}
			if(id_col < 0) throw("\nError: column " + id_name + " not found in the header of [" + file + "].\n");
			return;
		}
	}
	// Get the ID in the next line. multiallelic is true if the ALT column lists more than one allele.
	bool next(std::string& id, bool& multiallelic)
	{
		while(pending || std::getline(ifs, line)) {
			pending = false;
			size_t pos = 0;
			const int last_col = std::max(id_col, alt_col);
			bool found = false;
			multiallelic = false;
			for(int i=0; i<=last_col; ++i) {
				const size_t start = line.find_first_not_of(" \t\r", pos);
				if(start == std::string::npos) {
					if(i == 0) break; // blank line
					throw("\nError: too few columns in [" + file + "]: " + line + "\n");
				}
				pos = std::min(line.find_first_of(" \t\r", start), line.size());
				if(i == id_col) {
					id.assign(line, start, pos-start);
					found = true;
				}
				if(i == alt_col) multiallelic = line.find(',', start) < pos;
			}
			if(found) return true;
		}
		return false;
	}
private:
	std::string file;
	std::ifstream ifs;
	std::string line;
	int id_col, alt_col;
	bool pending;
};

static void report_multiallelic(const int num, const std::string& variant_file)
{
	if(num > 0) std::cout<<"Warning: "<<num<<" multiallelic variants in ["<<variant_file<<"] are excluded.\n";
}

// Remember to take advantage of Return Value Optimization in the main function.
std::map<std::string, std::pair<float, float> > read_phenotype_file(std::string phenotype_file, std::string trait_name, std::string error_variance_weight_name)
{
	std::map<std::string, std::pair<float, float> > indi2pheno_weight;
	std::ifstream ifs;
	std::string line;
	
	ifs.open(phenotype_file);
	if(!ifs.is_open()) {
		std::cout<<"Error: cannot open "<<phenotype_file<<std::endl;
		exit(1);
	}
	
	std::getline(ifs, line);
	if(line[line.size()-1] == '\r') line.erase(line.size()-1);
	std::vector<std::string> header = StrFunc::split(line, delimiter);
	
	int trait_col = StrFunc::find_token_in_header(trait_name, header, phenotype_file);
	int error_variance_weight_col = StrFunc::find_token_in_header(error_variance_weight_name, header, phenotype_file);
	// Beware of the situation where the last column is missing.
	while (std::getline(ifs, line)) {
		if(line[line.size()-1] == '\r') line.erase(line.size()-1);
		std::vector<std::string> cols = StrFunc::split(line, delimiter);
		if(!(header.size() == cols.size() || (line.back() == delimiter && header.size() == cols.size()+1))) {
			std::cout<<"\nError: "<<line<<" in "<<phenotype_file<<std::endl;
			exit(1);
		}
		if(error_variance_weight_col == na_col && cols.size() > trait_col && !cols[trait_col].empty())
			indi2pheno_weight[cols[0]] = std::make_pair(std::stof(cols[trait_col]), default_error_variance_weight);
		else if(cols.size() > error_variance_weight_col && !cols[error_variance_weight_col].empty() && cols.size() > trait_col && !cols[trait_col].empty())
			indi2pheno_weight[cols[0]] = std::make_pair(std::stof(cols[trait_col]), std::stof(cols[error_variance_weight_col]));
	}
	ifs.close();
	
	return indi2pheno_weight;
}

std::map<std::string, VectorXf> read_covariate_file(std::string covariate_file, std::vector<std::string>& covariate_names)
{
	std::map<std::string, VectorXf > indi2covar;
	int i;
	std::ifstream ifs;
	std::string line;
	
	ifs.open(covariate_file);
	if(!ifs.is_open()) {
		std::cout<<"Error: cannot open "<<covariate_file<<std::endl;
		exit(1);
	}
	
	std::map<std::string, int> name2col; 
	std::getline(ifs, line);
	if(line[line.size()-1] == '\r') line.erase(line.size()-1);
	std::vector<std::string> header = StrFunc::split(line, delimiter);
	std::cout<<"Covariates in covariate file: "<<std::endl;
	for (i=1; i<header.size(); ++i) {
		std::cout<<" "<<header[i];
		name2col[header[i]] = i;
	}
	std::cout<<std::endl;
	std::vector<int> covariate_cols;
	std::cout<<"Covariates in command line option: "<<std::endl;
	for (i=0; i<covariate_names.size(); ++i) {
		std::cout<<" "<<covariate_names[i];
		if(name2col.find(covariate_names[i]) == name2col.end()) {
			std::cout<<"\nError: ["<<covariate_names[i]<<"] not found in the header of covariate file."<<std::endl;
			exit(1);
		} else covariate_cols.push_back(name2col[covariate_names[i]]);
	}
	std::cout<<std::endl;
	VectorXf covars (covariate_cols.size());
	// Beware of the situation where the last column is missing.
	while (std::getline(ifs, line)) {
		if(line[line.size()-1] == '\r') line.erase(line.size()-1);
		std::vector<std::string> cols = StrFunc::split(line, delimiter);
		if(!(header.size() == cols.size() || (line.back() == delimiter && header.size() == cols.size()+1))) {
			std::cout<<"\nError: "<<line<<" in "<<covariate_file<<std::endl;
			exit(1);
		}
		if(covariate_cols.empty()) indi2covar[cols[0]] = VectorXf::Ones(1);
		else {
			for (i=0; i<covariate_cols.size(); ++i) {
				if(cols.size() > covariate_cols[i] && !cols[covariate_cols[i]].empty()) covars[i] = std::stof(cols[covariate_cols[i]]);
				else goto nextline;
			}
			indi2covar[cols[0]] = covars;
		}
		nextline:;
	}
	ifs.close();
	if(covariate_cols.empty()) covariate_names.push_back("intercept");
	return indi2covar;
}

void get_marker_weight(
	std::string marker_info_file, 
	std::string weight_name, 
	std::map<std::string, float >& marker2weight)
{
	marker2weight.clear();
	
	std::ifstream ifs;
	std::string line;
	
	ifs.open(marker_info_file);
	if(!ifs.is_open()) {
		std::cout<<"Error: cannot open "<<marker_info_file<<std::endl;
		exit(1);
	}
	
	std::getline(ifs, line);
	if(line[line.size()-1] == '\r') line.erase(line.size()-1);
	std::vector<std::string> header = StrFunc::split(line, delimiter);
	
	int weight_col = StrFunc::find_token_in_header(weight_name, header, marker_info_file);
	
	while (std::getline(ifs, line)) {
		if(line[line.size()-1] == '\r') line.erase(line.size()-1);
		std::vector<std::string> cols = StrFunc::split(line, delimiter);
		if(!(header.size() == cols.size() || (line.back() == delimiter && header.size() == cols.size()+1))) {
			std::cout<<"\nError: "<<line<<" in "<<marker_info_file<<std::endl;
			exit(1);
		}
		if(weight_col == na_col) {
				marker2weight[cols[0]] = default_marker_effvar_weight;
		} else if(cols.size() > weight_col && !cols[weight_col].empty()) {
			marker2weight[cols[0]] = std::stof(cols[weight_col]);
		}
	}
	ifs.close();
}

std::map<std::string, Vector3d> get_geno_coding(std::string marker_info_file, std::vector<std::string>& coding_names)
{
	if(coding_names.size() != 3) throw("\nError: there should be 3 tokens for genotype coding.\n");

	std::map<std::string, Vector3d > marker2codes;
	int i;
	std::ifstream ifs;
	std::string line;
	
	ifs.open(marker_info_file);
	if(!ifs.is_open()) {
		std::cout<<"Error: cannot open "<<marker_info_file<<std::endl;
		exit(1);
	}
	
	std::map<std::string, int> name2col; 
	std::getline(ifs, line);
	if(line[line.size()-1] == '\r') line.erase(line.size()-1);
	std::vector<std::string> header = StrFunc::split(line, delimiter);
	for (i=1; i<header.size(); ++i) {
		name2col[header[i]] = i;
	}
	std::vector<int> coding_cols;
	std::cout<<"\nCustom genotype coding specified:\n";
	std::cout<<" A1A1 <=> ["<<coding_names[0]<<"]\n";
	std::cout<<" A1A2 <=> ["<<coding_names[1]<<"]\n";
	std::cout<<" A2A2 <=> ["<<coding_names[2]<<"]\n\n";
	for (i=0; i<coding_names.size(); ++i) {
		if(name2col.find(coding_names[i]) == name2col.end()) {
			std::cout<<"\nError: ["<<coding_names[i]<<"] not found in the header of SNP info file."<<std::endl;
			exit(1);
		} else coding_cols.push_back(name2col[coding_names[i]]);
	}

	Vector3d codes;
	// Beware of the situation where the last column is missing.
	while (std::getline(ifs, line)) {
		if(line[line.size()-1] == '\r') line.erase(line.size()-1);
		std::vector<std::string> cols = StrFunc::split(line, delimiter);
		if(!(header.size() == cols.size() || (line.back() == delimiter && header.size() == cols.size()+1))) {
			std::cout<<"\nError: "<<line<<" in "<<marker_info_file<<std::endl;
			exit(1);
		}
		for (i=0; i<coding_cols.size(); ++i) {
			if(cols.size() > coding_cols[i] && !cols[coding_cols[i]].empty()) codes(i) = std::stod(cols[coding_cols[i]]);
			else goto nextline;
		}
		marker2codes[cols[0]] = codes;
		nextline:;
	}
	ifs.close();
	return marker2codes;
}

void get_subject_set(
	const std::string subject_set_file,
	const std::string sample_file,
	std::vector<bool>& bindi,
	std::vector<std::string>& indi_keep )
{
	bindi.clear();
	indi_keep.clear();
	
	std::ifstream ifs;
	std::string line;
	std::set<std::string> keep;
	
	if(subject_set_file != "") {
		ifs.open(subject_set_file);
		if(!ifs.is_open()) {
			std::cout<<"Error: cannot open "<<subject_set_file<<std::endl;
			exit(1);
		}
		while( std::getline(ifs, line) ){
			if(line[line.size()-1] == '\r') line.erase(line.size()-1);
			if(line.size() < 1) continue;
			keep.insert(line);
		}
		ifs.clear();
		ifs.close();
	}
	
	PlinkIdReader reader(sample_file, "IID");
	std::string iid;
	bool multiallelic;
	while(reader.next(iid, multiallelic)) {
		if(keep.empty() || (keep.find(iid) != keep.end())) {
			bindi.push_back(true);
			indi_keep.push_back(iid);
		} else bindi.push_back(false);
	}
}

void get_marker_set_by_weight(
	const std::map<std::string, float >& marker2weight, 
	const std::string variant_file,
	std::vector<bool>& bmarker,
	std::vector<double>& gvec )
{
	bmarker.clear();
	gvec.clear();
	
	PlinkIdReader reader(variant_file, "ID");
	std::string snp;
	bool multiallelic;
	int multiallelic_num = 0;
	while(reader.next(snp, multiallelic)) {
		if(marker2weight.find(snp) != marker2weight.end()) {
			if(multiallelic) {
				bmarker.push_back(false);
				++ multiallelic_num;
				continue;
			}
			bmarker.push_back(true);
			gvec.push_back(marker2weight.at(snp));
		} else bmarker.push_back(false);
	}
	report_multiallelic(multiallelic_num, variant_file);
}

void get_marker_set_by_codes(
	const std::map<std::string, float >& marker2weight,
	const std::map<std::string, Vector3d >& marker2codes,
	const std::string variant_file,
	std::vector<bool>& bmarker,
	std::vector<double>& gvec,
	std::vector<Vector3d>& code_vec )
{
	bmarker.clear();
	gvec.clear();
	
	PlinkIdReader reader(variant_file, "ID");
	std::string snp;
	bool multiallelic;
	int multiallelic_num = 0;
	while(reader.next(snp, multiallelic)) {
		if(marker2weight.find(snp) != marker2weight.end() && marker2codes.find(snp) != marker2codes.end()) {
			if(multiallelic) {
				bmarker.push_back(false);
				++ multiallelic_num;
				continue;
			}
			bmarker.push_back(true);
			gvec.push_back(marker2weight.at(snp));
			code_vec.push_back(marker2codes.at(snp));
		} else bmarker.push_back(false);
	}
	report_multiallelic(multiallelic_num, variant_file);
}
