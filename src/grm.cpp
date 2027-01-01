#include "mph.h"
#include "geno_reader.h"
#include <fcntl.h>
#include <unistd.h>

/*
Standardize or code genotypes for a subset of variants. 
type: 'A' for additive, 'D' for dominance, and 'C' for custom coding (code_sm). 
Allele frequencies are computed from non-missing genotypes. 
A missing genotype takes the mean value of non-missing genotypes.
*/
static void code_genotypes(const char type, const float min_maf, const float min_hwep, 
	Ref<MatrixXd> SS, const Ref<MatrixXc>& kmat, const Ref<VectorXd>& hwep, Ref<VectorXd> swt, const Ref<const Matrix3Xd>& code_sm)
{
	const int n = kmat.rows();
	#pragma omp parallel for
	for(int s=0; s<kmat.cols(); ++s) {
		const signed char* geno = kmat.col(s).data();
		int n1 = 0, n2 = 0, nmis = 0;
		for(int l=0; l<n; ++l) {
			n1 += (geno[l] == 1);
			n2 += (geno[l] == 2);
			nmis += (geno[l] == GENO_MISSING);
		}
		const int nobs = n - nmis;
		const double pfreq = nobs>0 ? (n1 + 2.0*n2)/nobs/2. : 0;
		if(hwep(s)<min_hwep || (float)pfreq>=1-min_maf || (float)pfreq<=min_maf || swt(s)<=0) {
			swt(s) = 0;
			SS.col(s).setZero();
			continue;
		}
		
		double value[4];
		if(type == 'A') {
			const double scale = std::sqrt(swt(s)/(2*pfreq*(1-pfreq)));
			for(int k=0; k<3; ++k) value[k] = (k - 2*pfreq) * scale;
			value[GENO_MISSING] = 0;
		} else {
			if(type == 'D') {
				value[0] = pfreq/(pfreq - 1.0);
				value[1] = 1.0;
				value[2] = (pfreq - 1.0)/pfreq;
			} else {
				for(int k=0; k<3; ++k) value[k] = code_sm(k,s);
			}
			if(swt(s)>1.000001 || swt(s)<0.999999) {
				for(int k=0; k<3; ++k) value[k] *= std::sqrt(swt(s));
			}
			value[GENO_MISSING] = ((nobs-n1-n2)*value[0] + n1*value[1] + n2*value[2])/nobs;
		}
		double* out = SS.col(s).data();
		for(int l=0; l<n; ++l) out[l] = value[geno[l]];
	}
}

void calc_grm_by_subset(const char grm_type, const float min_maf, const float min_hwep, 
	Ref<MatrixXd> SS, const Ref<MatrixXc>& kmat, const Ref<VectorXd>& hwep, Ref<VectorXd> swt, 
	Ref<MatrixXd> grm, double &sumwt, int &post_qc_marker_num)
{
	code_genotypes(grm_type, min_maf, min_hwep, SS, kmat, hwep, swt, Matrix3Xd());
	// GRM += ZWZ', where Z=subset(standardized genotypes).
	grm.selfadjointView<Lower>().rankUpdate(SS);
	post_qc_marker_num += (swt.array()!=0).count();
	sumwt += swt.sum();
}

void calc_custom_grm_by_subset(const float min_maf, const float min_hwep, 
	Ref<MatrixXd> SS, const Ref<MatrixXc>& kmat, const Ref<VectorXd>& hwep, Ref<VectorXd> swt, const Ref<Matrix3Xd>& code_sm, 
	Ref<MatrixXd> grm, double &sumwt, int &post_qc_marker_num)
{
	code_genotypes('C', min_maf, min_hwep, SS, kmat, hwep, swt, code_sm);
	// GRM += ZWZ', where Z=subset(custom genotype codes).
	grm.selfadjointView<Lower>().rankUpdate(SS);
	post_qc_marker_num += (swt.array()!=0).count();
	sumwt += swt.sum();
}

void write_grm_into_file(const std::string bin_file_prefix, const std::vector<std::string>& indi_keep, const float sum2pq, const Ref<MatrixXf> grm)
{
	int num = indi_keep.size();
	std::cout<<"There are "<<num<<" individuals in GRM."<<std::endl;

	int i;

	std::string indi_file = bin_file_prefix + ".grm.iid";
	std::ofstream ofs_indi (indi_file, std::ofstream::out);
	for(i=0; i<num; ++i)
		ofs_indi<<indi_keep[i]<<std::endl;
	ofs_indi.close();
	
	std::string bin_file = bin_file_prefix + ".grm.bin";
	std::ofstream ofs_bin (bin_file, std::ofstream::binary);
	ofs_bin.write((char*)(&num), sizeof(int));
	ofs_bin.write((char*)(&sum2pq), sizeof(float));
	for(i=0; i<num; ++i) 
		ofs_bin.write((char*)grm.col(i).tail(num-i).data(), (num-i)*sizeof(float));
	ofs_bin.close();
}

void write_dGRM_into_file(const std::string bin_file_prefix, const std::vector<std::string>& indi_keep, const float sum2pq, const Ref<MatrixXd> grm)
{
	int num = indi_keep.size();
	std::cout<<"There are "<<num<<" individuals in GRM."<<std::endl;

	int i;

	std::string indi_file = bin_file_prefix + ".grm.iid";
	std::ofstream ofs_indi (indi_file, std::ofstream::out);
	for(i=0; i<num; ++i)
		ofs_indi<<indi_keep[i]<<std::endl;
	ofs_indi.close();
	
	std::string bin_file = bin_file_prefix + ".grm.bin";
	std::ofstream ofs_bin (bin_file, std::ofstream::binary);
	ofs_bin.write((char*)(&num), sizeof(int));
	ofs_bin.write((char*)(&sum2pq), sizeof(float));
	VectorXf colvec(num);
	for(i=0; i<num; ++i) {
		colvec.tail(num-i) = grm.col(i).tail(num-i).cast<float>();
		ofs_bin.write((char*)colvec.tail(num-i).data(), (num-i)*sizeof(float));
	}
	ofs_bin.close();
}

int get_grm_dim(const std::string binary_grm_file_prefix)
{
	std::ifstream ifs;
	std::string line;
	int i=0;
	// read individual list file
	std::string indi_file = binary_grm_file_prefix + ".grm.iid";
	ifs.open(indi_file);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<indi_file<<std::endl;
		exit(1);
	}
	while (std::getline(ifs, line))
		i++;
	ifs.close();
	return(i);
}

void get_grm_indi(const std::string indi_file, std::vector<std::string>& indi_keep)
{
	std::ifstream ifs;
	std::string line;
	// read individual list file
	ifs.open(indi_file);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<indi_file<<std::endl;
		exit(1);
	}
	indi_keep.clear();
	while (std::getline(ifs, line)) {
		if(line[line.size()-1] == '\r') line.erase(line.size()-1);
		indi_keep.push_back(line);
	}
	ifs.close();
}

/*
1) grm's dim is the same as the size of indi_keep.
2) Only the lower triangular part of grm is referenced.
*/
void read_grm_from_file(const std::string binary_grm_file_prefix, const std::vector<std::string>& indi_keep, float& sum2pq, Ref<MatrixXf> grm, bool verbose)
{
	// quick check 1
	if(indi_keep.size() != grm.cols()) 
		throw("\nInconsistency of GRM dimension found in read_grm_from_file().\n");
	std::ifstream ifs;
	std::string line;
	int i=0;
	// read individual list file
	std::string indi_file = binary_grm_file_prefix + ".grm.iid";
	ifs.open(indi_file);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<indi_file<<std::endl;
		exit(1);
	}
	if(verbose) std::cout<<"Reading GRM IID file from ["+indi_file+"]."<<std::endl;
	
	std::map<std::string, int> indi2idx;
	while (std::getline(ifs, line)) {
		if(line[line.size()-1] == '\r') line.erase(line.size()-1);
		indi2idx[line] = i++;
	}
	ifs.close();
	if(verbose) std::cout<<"There are "<<i<<" individuals in GRM file."<<std::endl;
	
	//read binary GRM file
	std::string grm_file = binary_grm_file_prefix + ".grm.bin";
	int pfd = open(grm_file.c_str(), O_RDONLY);
	if(pfd == -1) {
		std::cout<<"Cannot open "<<grm_file<<std::endl;
		exit(1);
	}
	if(verbose) std::cout<<"Reading GRM BIN file from ["+grm_file+"]."<<std::endl;
	int num;
	read(pfd, (void*)(&num), sizeof(int));
	read(pfd, (void*)(&sum2pq), sizeof(float));
	if(num != i) throw("\nInconsistency between GRM IID file and GRM BIN file found regarding population size.\n");

	const int grm_dim = indi_keep.size();
	ArrayXi vidx(grm_dim);
	for(i=0; i<grm_dim; ++i) {
		if(indi2idx.find(indi_keep[i]) == indi2idx.end()) 
			throw("\n" + indi_keep[i] + " found in phenotype/genotype/subject files but not in the GRM file [" + indi_file + "].\nRemove it in phenotype/subject file and retry.\n");
		else vidx(i) = indi2idx.at(indi_keep[i]);
	}
	ArrayXi vidx0 = vidx;
	bool cont_idx = true;
	if(vidx(vidx.size()-1) - vidx(0) != vidx.size() - 1) {
		cont_idx = false;
		std::sort(vidx.data(), vidx.data()+vidx.size());
	}
	
	#pragma omp parallel
	{
		VectorXf buf(num);
		#pragma omp for
		for(int k=0; k<vidx.size(); ++k) {
			int i = vidx(k);
			std::uint64_t offset = static_cast<std::uint64_t>(2*num - i + 1) * i / 2 * sizeof(float) + sizeof(int) + sizeof(float);
			pread64(pfd, (void*)buf.tail(num-i).data(), (num-i)*sizeof(float), offset);
			if(cont_idx) grm.col(k).tail(grm_dim-k) = buf.segment(i,grm_dim-k);
			else grm.col(k).tail(grm_dim-k) = buf(vidx.tail(grm_dim-k));
		}
	}
	close(pfd);
	
	// Do not use selfadjointView to fill upper triangle. It is slow.
	// Better use grm.triangularView<StrictlyUpper>() = grm.transpose();
	
	if(cont_idx) return;
	else if((vidx-vidx0==0).all()) return;
	else {
		// Filling the upper triangular part is only necessary for reordering.
		mirror_triangle(grm, false);
		
		std::map<int, int> midx;
		for(int i=0; i<vidx.size(); ++i) 
			midx[vidx(i)] = i;
		ArrayXi pidx(grm_dim);
		for(int i=0; i<vidx0.size(); ++i) 
			pidx(i) = midx.at(vidx0(i));
		
		#pragma omp parallel
		{
			VectorXf buf(grm_dim); // necessary for indexing
			#pragma omp for
			for(int i=0; i<grm_dim; ++i) {
				buf = grm.col(i)(pidx);
				grm.col(i) = buf;
			}
		}
		PermutationMatrix<Dynamic, Dynamic> tr;
		tr.indices() = pidx;
		grm = grm * tr;
	}
}

// TODO: modify GRM reading and GRM triangularView filling following the above function. 
void read_dGRM_from_file(const std::string binary_grm_file_prefix, const std::vector<std::string>& indi_keep, float& sum2pq, Ref<MatrixXd> grm)
{
	std::ifstream ifs;
	std::string line;
	int i=0, j;
	// read individual list file
	std::string indi_file = binary_grm_file_prefix + ".grm.iid";
	ifs.open(indi_file);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<indi_file<<std::endl;
		exit(1);
	}
	std::cout<<"Reading GRM IID file from ["+indi_file+"]."<<std::endl;
	
	std::map<std::string, int> indi2idx;
	std::vector<std::string> grm_iid;
	while (std::getline(ifs, line)) {
		if(line[line.size()-1] == '\r') line.erase(line.size()-1);
		indi2idx[line] = i++;
		grm_iid.push_back(line);
	}
	ifs.close();
	std::cout<<"There are "<<i<<" individuals in GRM file."<<std::endl;
	
	//read binary GRM file
	std::string grm_file = binary_grm_file_prefix + ".grm.bin";
	ifs.open(grm_file, std::ios::binary);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<grm_file<<std::endl;
		exit(1);
	}
	std::cout<<"Reading GRM BIN file from ["+grm_file+"]."<<std::endl;
	int num;
	ifs.read((char*)(&num), sizeof(int));
	ifs.read((char*)(&sum2pq), sizeof(float));
	if(num != i) throw("\nInconsistency between GRM IID file and GRM BIN file found regarding population size.\n");

	int grm_dim = indi_keep.size();
	for(i=0; i<grm_dim; ++i) {
		if(indi2idx.find(indi_keep[i]) == indi2idx.end()) 
			throw("\n" + indi_keep[i] + " found in phenotype/genotype/subject files but not in the GRM file [" + indi_file + "].\nRemove it in phenotype/subject file and retry.\n");
	}
	
	VectorXf colvec(num);
	for(i=0; i<num; ++i) {
		ifs.read((char*)colvec.tail(num-i).data(), (num-i)*sizeof(float));
		grm.col(i) = colvec.cast<double>();
	}
	ifs.close();
	
	grm.triangularView<StrictlyUpper>() = grm.transpose();

	for(i=0; i<grm_dim; ++i) {
		j = indi2idx[indi_keep[i]];
		if(i == j) continue;
		grm.col(i).swap(grm.col(j));
		grm.row(i).swap(grm.row(j));

		grm_iid[j] = grm_iid[i];
		indi2idx[grm_iid[j]] = j;
	}

}

void merge_grms(const std::string grm_list_file, const std::vector<std::string>& indi_keep, float& out_sum2pq, Ref<MatrixXf> out_grm)
{
	std::ifstream ifs;
	std::string line;
	// read individual list file
	ifs.open(grm_list_file);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<grm_list_file<<std::endl;
		exit(1);
	}
	std::cout<<"Reading the GRM list from ["+grm_list_file+"]."<<std::endl;
	
	set_zero(out_grm, true);
	out_sum2pq = 0;
	
	MatrixXf grm (indi_keep.size(), indi_keep.size());
	use_small_pages(grm);
	float sum2pq;
	while (std::getline(ifs, line)) {
		if(line[line.size()-1] == '\r') line.erase(line.size()-1);
		std::stringstream ss(line);
		std::string vc_i;
		ss >> vc_i;
		read_grm_from_file(vc_i, indi_keep, sum2pq, grm);
		add_lower(out_grm, grm, 1);
		out_sum2pq += sum2pq;
		std::cout<<"GRM ["<<vc_i<<"] has been merged."<<std::endl;
	}
	ifs.close();
}

void deduct_grms(const std::string grm_list_file, const std::vector<std::string>& indi_keep, float& out_sum2pq, Ref<MatrixXf> out_grm)
{
	std::ifstream ifs;
	std::string line;
	// read individual list file
	ifs.open(grm_list_file);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<grm_list_file<<std::endl;
		exit(1);
	}
	std::cout<<"Reading the GRM list from ["+grm_list_file+"]."<<std::endl;
	
	int line_num = 0;
	
	MatrixXf grm (indi_keep.size(), indi_keep.size());
	use_small_pages(grm);
	float sum2pq;
	while (std::getline(ifs, line)) {
		line_num ++;
		if(line[line.size()-1] == '\r') line.erase(line.size()-1);
		std::stringstream ss(line);
		std::string vc_i;
		ss >> vc_i;
		read_grm_from_file(vc_i, indi_keep, sum2pq, grm);
		if(line_num == 1) {
			set_zero(out_grm, true);
			add_lower(out_grm, grm, 1);
			out_sum2pq = sum2pq;
			std::cout<<"GRM ["<<vc_i<<"] has been read."<<std::endl;
		} else {
			add_lower(out_grm, grm, -1);
			out_sum2pq -= sum2pq;
			std::cout<<"GRM ["<<vc_i<<"] has been deducted."<<std::endl;
			
			if(out_sum2pq <=0) throw("\nError: --deduct_grms results in negative semidefinite GRM.\n");
		}
	}
	ifs.close();
}

void sum_grms(const std::string grm_list_file, const std::vector<std::string>& indi_keep, float& gvar, Ref<MatrixXf> out_grm)
{
	std::ifstream ifs;
	std::string line;
	// read individual list file
	ifs.open(grm_list_file);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<grm_list_file<<std::endl;
		exit(1);
	}
	std::cout<<"Reading the GRM list from ["+grm_list_file+"]."<<std::endl;
	
	gvar = 0;
	set_zero(out_grm, true);
	
	MatrixXf grm (indi_keep.size(), indi_keep.size());
	use_small_pages(grm);
	float sum2pq;
	while (std::getline(ifs, line)) {
		if(line[line.size()-1] == '\r') line.erase(line.size()-1);
		std::stringstream ss(line);
		std::string vc_i;
		float wt = 1.0;
		ss >> vc_i >> wt;
		read_grm_from_file(vc_i, indi_keep, sum2pq, grm);
		add_lower(out_grm, grm, wt/sum2pq);
		gvar += wt;
		std::cout<<"GRM ["<<vc_i<<"] has been added."<<std::endl;
	}
	ifs.close();
}

void make_core(const std::string grm_list_file, const std::vector<std::string>& indi_keep, const std::string output_file)
{
	std::vector<std::string> vc;
	std::vector<std::string> lab;
	std::ifstream ifs;
	std::string line;
	// read GRM list file
	ifs.open(grm_list_file);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<grm_list_file<<std::endl;
		exit(1);
	}
	std::cout<<"Reading the GRM list from ["+grm_list_file+"]."<<std::endl;
	while (std::getline(ifs, line)) {
		if(line[line.size()-1] == '\r') line.erase(line.size()-1);
		std::stringstream  ss(line);
		std::string vc_i;
		std::string lab_i = "";
		ss >> vc_i >> lab_i;
		vc.push_back(vc_i);
		lab.push_back(lab_i);
	}
	ifs.close();
	for(int i=0; i<lab.size(); ++i) {
		if(lab[i] == "") lab[i] = std::to_string(i+1);
	}
	std::cout<<"There are "<<vc.size()<<" matrices in the list.\n"<<std::endl;
	if(vc.size()<2) throw("\nError: --make_core requires at least 2 VCs in --grm_list.\n");
	
	const int n_packed = vc.size();
	std::vector<MatrixXf> gg(n_packed);
	MatrixXf grm(indi_keep.size(), indi_keep.size());
	float sumwt;
	for(int i=0; i<vc.size(); ++i) {
		line = vc[i];
		read_grm_from_file(line, indi_keep, sumwt, grm);
		std::cout<<"GRM ["<<line<<"] has been obtained.\n";
		
		std::cout<<"Computing Cholesky("<<line<<") = L * U."<<std::endl;
		grm.triangularView<Lower>() /= sumwt;
		grm.diagonal().array() += 1e-4; // to improve PD
		LLT<Ref<MatrixXf> > llt(grm);
		
		gg[i] = llt.matrixL();
		std::cout<<"Matrix L for ["<<line<<"] has been obtained."<<std::endl;
	}
	
	for(int i=0; i<vc.size(); ++i) {
		for(int j=i+1; j<vc.size(); ++j) {
			std::cout<<"\nMaking the CORE relationship matrix for "<<lab[i]<<"x"<<lab[j]<<std::endl;
			grm.noalias() = gg[i] * gg[j].transpose();
			grm.triangularView<StrictlyLower>() += grm.transpose();
			grm.diagonal() *= 2.;
			
			std::string this_output = output_file + ".core." + lab[i] + "x" + lab[j];
			write_grm_into_file(this_output, indi_keep, 1, grm);
			std::cout<<"Written the CORE relationship matrix to "<<this_output<<std::endl;
		}
	}
}

// Copy the strictly lower triangle of grm into the strictly upper (transposed) or strictly lower triangle of out.
static void store_triangle(MatrixXf& out, const MatrixXf& grm, const bool to_upper)
{
	const int n = grm.rows(), tile = 128;
	#pragma omp parallel for schedule(dynamic)
	for(int j0=0; j0<n; j0+=tile) {
		const int nj = std::min(tile, n-j0);
		for(int i0=j0; i0<n; i0+=tile) {
			const int ni = std::min(tile, n-i0);
			if(i0 == j0) {
				for(int j=j0; j<j0+nj; ++j)
					for(int i=j+1; i<j0+nj; ++i) (to_upper ? out(j,i) : out(i,j)) = grm(i,j);
			} else if(to_upper) out.block(j0,i0,nj,ni) = grm.block(i0,j0,ni,nj).transpose();
			else out.block(i0,j0,ni,nj) = grm.block(i0,j0,ni,nj);
		}
	}
}

// Strictly lower triangle of out = elementwise product of two matrices, each stored in an upper or lower triangle.
static void multiply_triangles(MatrixXf& out, const MatrixXf& a, const bool a_upper, const MatrixXf& b, const bool b_upper)
{
	const int n = out.rows(), tile = 128;
	#pragma omp parallel for schedule(dynamic)
	for(int j0=0; j0<n; j0+=tile) {
		const int nj = std::min(tile, n-j0);
		for(int i0=j0; i0<n; i0+=tile) {
			const int ni = std::min(tile, n-i0);
			if(i0 == j0) {
				for(int j=j0; j<j0+nj; ++j)
					for(int i=j+1; i<j0+nj; ++i) out(i,j) = (a_upper ? a(j,i) : a(i,j)) * (b_upper ? b(j,i) : b(i,j));
				continue;
			}
			if(a_upper) out.block(i0,j0,ni,nj) = a.block(j0,i0,nj,ni).transpose();
			else out.block(i0,j0,ni,nj) = a.block(i0,j0,ni,nj);
			if(b_upper) out.block(i0,j0,ni,nj).array() *= b.block(j0,i0,nj,ni).transpose().array();
			else out.block(i0,j0,ni,nj).array() *= b.block(i0,j0,ni,nj).array();
		}
	}
}

void make_fore(const std::string grm_list_file, const std::vector<std::string>& indi_keep, const std::string output_file)
{
	std::vector<std::string> vc;
	std::vector<std::string> lab;
	std::ifstream ifs;
	std::string line;
	// read GRM list file
	ifs.open(grm_list_file);
	if(!ifs.is_open()) {
		std::cout<<"Cannot open "<<grm_list_file<<std::endl;
		exit(1);
	}
	std::cout<<"Reading the GRM list from ["+grm_list_file+"]."<<std::endl;
	while (std::getline(ifs, line)) {
		if(line[line.size()-1] == '\r') line.erase(line.size()-1);
		std::stringstream  ss(line);
		std::string vc_i;
		std::string lab_i = "";
		ss >> vc_i >> lab_i;
		vc.push_back(vc_i);
		lab.push_back(lab_i);
	}
	ifs.close();
	for(int i=0; i<lab.size(); ++i) {
		if(lab[i] == "") lab[i] = std::to_string(i+1);
	}
	std::cout<<"There are "<<vc.size()<<" matrices in the list.\n"<<std::endl;
	
	const int n_packed = (vc.size() - 1)/2 + 1;
	MatrixXf dd (indi_keep.size(), vc.size());
	std::vector<MatrixXf> gg(n_packed);
	MatrixXf grm(indi_keep.size(), indi_keep.size());
	use_small_pages(grm);
	float sumwt;
	for(int i=0; i<vc.size(); ++i) {
		line = vc[i];
		read_grm_from_file(line, indi_keep, sumwt, grm);
		
		divide_lower(grm, sumwt);
		
		// Even-numbered GRMs are stored in the strictly upper triangle and odd-numbered ones in the strictly lower.
		if(i % 2 == 0) {
			gg[i/2].resize(grm.rows(), grm.cols());
			if(i+1 == vc.size()) use_small_pages(gg[i/2]);
		}
		store_triangle(gg[i/2], grm, i % 2 == 0);
		dd.col(i) = grm.diagonal();
		
		std::cout<<"GRM ["<<line<<"] has been obtained."<<std::endl;
	}
	
	for(int i=0; i<vc.size(); ++i) {
		for(int j=i; j<vc.size(); ++j) {
			std::cout<<"\nMaking the FORE relationship matrix for "<<lab[i]<<"x"<<lab[j]<<std::endl;
			multiply_triangles(grm, gg[i/2], i % 2 == 0, gg[j/2], j % 2 == 0);
			grm.diagonal() = dd.col(i).array() * dd.col(j).array();
			float scaling = grm.trace()/indi_keep.size();
			divide_lower(grm, scaling);
			
			std::string this_output = output_file + ".fore." + lab[i] + "x" + lab[j];
			write_grm_into_file(this_output, indi_keep, 1, grm);
			std::cout<<"Written the CORE relationship matrix to "<<this_output<<std::endl;
		}
	}
}
