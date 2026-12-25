// ALTERED SOURCE VERSION. This file belongs to FluidX3D (commit 9f3a995, 7 Sep 2026) by Dr. Moritz Lehmann (https://github.com/ProjectPhysX/FluidX3D)
// and was changed by Samarjith Biswas in November and December 2026. It is not the original software. Change: a new setup, the vortex pair.
// Licence: see LICENSE.md.
#include "setup.hpp"
#include <complex>

// A counter-rotating pair of Lamb-Oseen vortices in still air, the textbook model of a rolled-up
// aircraft wake. Required in defines.hpp: FP16C, SUBGRID; GRAPHICS off; no solids (box periodic in x, y, z).
// Lattice: x = flight direction (one Crow wavelength long), y = spanwise, z = up.
//
// Initial field: two vortex ROWS (period Ly in y), circulation -G at y0-b/2 (left) and +G at y0+b/2 (right), so the pair sinks
// (-z). Point-vortex rows (exact cot sums, plus 2 images in z each way, so the field is periodic in y and z) with the nearest
// image replaced by a Lamb-Oseen vortex, u_theta = G/(2 pi r) (1-exp(-r^2/a^2)). A uniform upward stream equal to the
// predicted sink speed of the periodic row, V_row = G/(2 Ly) cot(pi b/Ly), keeps the pair in view (co-moving frame).
// Seed: the symmetric Crow mode, amplitude amp*b, wavenumber 2 pi/Lx, in planes theta from the horizontal: segments displaced
// inward move down, outward move up. Density from the radial pressure balance of each Lamb-Oseen vortex.
//
// Outputs (out_dir): frame.txt (all parameters), track.bin (every track_every steps, per x slice and per half: circulation of
// the half plane, core centroid y z, peak vorticity), and from snap_from on every snap_every steps qs/qs_NNNN.bin (signed-sqrt
// Q byte + lab-frame speed byte for every cell) for the pictures.

static double seconds_since(const std::chrono::steady_clock::time_point& t0) { return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); }
static void write_header(std::ofstream& out, const string& text) { char h[256] = {0}; snprintf(h, sizeof(h), "%s\n", text.c_str()); out.write(h, 256); }
typedef std::complex<double> cd;
static const double PI_D = 3.14159265358979323846;


// Restart file = rho and u of every cell (float32), written at the end of a block and every state_every steps; the restart starts from the local
// equilibrium of that field, so only the small non-equilibrium part is lost. Two files are kept in turn.
static void st_write(const string& p, LBM& lbm, const ulong now, const ulong extra) {
	lbm.rho.read_from_device(); lbm.u.read_from_device();
	const ulong N = lbm.get_N(); std::ofstream o(p+".part", std::ios::out|std::ios::binary); ulong h[4] = { 0x36455441545334ull, now, N, extra }; o.write((const char*)h, sizeof(h));
	vector<float> b(1u<<20); for(int k=0; k<4; k++) for(ulong i=0ull; i<N; i+=b.size()) { const ulong m = min((ulong)b.size(), N-i); for(ulong j=0ull; j<m; j++) b[j] = k==0 ? lbm.rho[i+j] : k==1 ? lbm.u.x[i+j] : k==2 ? lbm.u.y[i+j] : lbm.u.z[i+j]; o.write((const char*)b.data(), (std::streamsize)(m*sizeof(float))); }
	const bool ok = o.good(); o.close(); if(ok) { std::remove(p.c_str()); std::rename((p+".part").c_str(), p.c_str()); print_info("STATE "+p+" step "+to_string(now)); } else print_info("FAIL: state not written");
}
static bool st_head(const string& p, const ulong N, ulong& now, ulong& extra) { std::ifstream f(p, std::ios::in|std::ios::binary); ulong h[4] = {0}; f.read((char*)h, sizeof(h)); if(!f.good()||h[0]!=0x36455441545334ull||h[2]!=N) return false; now = h[1]; extra = h[3]; return true; }
static void st_read(const string& p, LBM& lbm) {
	const ulong N = lbm.get_N(); std::ifstream f(p, std::ios::in|std::ios::binary); f.seekg(32); vector<float> b(1u<<20);
	for(int k=0; k<4; k++) for(ulong i=0ull; i<N; i+=b.size()) { const ulong m = min((ulong)b.size(), N-i); f.read((char*)b.data(), (std::streamsize)(m*sizeof(float))); for(ulong j=0ull; j<m; j++) { if(k==0) lbm.rho[i+j] = b[j]; else if(k==1) lbm.u.x[i+j] = b[j]; else if(k==2) lbm.u.y[i+j] = b[j]; else lbm.u.z[i+j] = b[j]; } }
	if(!f.good()) { print_info("FAIL: restart file too short"); exit(6); }
}
static string st_latest(const string& dir, const ulong N, ulong& now, ulong& extra) { string best = ""; now = 0ull; for(int k=0; k<2; k++) { const string p = dir+"state_"+to_string((uint)k)+".bin"; ulong t = 0ull, e = 0ull; if(st_head(p, N, t, e)&&t>now) { now = t; extra = e; best = p; } } return best; }
static void vel_write(const string& path, LBM& lbm, const uint* r, const ulong now) { // int16, u*2e5, three components, x fastest; the caller has read u from the device
	const uint Nx = lbm.get_Nx(), Ny = lbm.get_Ny(); const ulong M = (ulong)(r[1]-r[0])*(ulong)(r[3]-r[2])*(ulong)(r[5]-r[4]); vector<short> b(3ull*M); const ulong wx = r[1]-r[0], wy = r[3]-r[2];
	parallel_for(r[5]-r[4], [&](uint kz) { for(uint y=r[2]; y<r[3]; y++) for(uint x=r[0]; x<r[1]; x++) { const ulong n = (ulong)x+((ulong)y+(ulong)(kz+r[4])*(ulong)Ny)*(ulong)Nx, m = (ulong)(x-r[0])+((ulong)(y-r[2])+(ulong)kz*wy)*wx;
		b[m] = (short)clamp((int)lrintf(lbm.u.x[n]*2E5f), -32767, 32767); b[M+m] = (short)clamp((int)lrintf(lbm.u.y[n]*2E5f), -32767, 32767); b[2ull*M+m] = (short)clamp((int)lrintf(lbm.u.z[n]*2E5f), -32767, 32767); } });
	create_folder(path); std::ofstream o(path+".part", std::ios::out|std::ios::binary); char h[128] = {0}; snprintf(h, sizeof(h), "VEL1 %u %u %u %u %u %u %llu\n", r[0], r[1], r[2], r[3], r[4], r[5], (unsigned long long)now); o.write(h, 128); o.write((const char*)b.data(), (std::streamsize)(3ull*M*sizeof(short))); o.close(); std::remove(path.c_str()); std::rename((path+".part").c_str(), path.c_str());
}

void main_setup() { // required in defines.hpp: FP16C, SUBGRID
	const auto t_start = std::chrono::steady_clock::now();
	float b0 = 50.0f, a_b = 0.1f, V = 0.01f, re_gamma = 20000.0f, lx_b = 8.6f, ly_b = 6.0f, lz_b = 8.0f;
	float amp = 0.01f, theta_deg = 48.0f, t_end = 9.0f, track_every = 50.0f, snap_every = 250.0f, snap_from = 0.0f, max_seconds = 0.0f;
	float vel_every = 100.0f, state_every = 5000.0f, block_seconds = 780.0f; uint vb[6] = {0u,0u,0u,0u,0u,0u};
	string out_dir = get_exe_path()+"out/";
	{
#pragma warning(suppress: 4996)
		const char* env = getenv("WK_CASE");
		const string path = env!=nullptr&&string(env)!="" ? string(env) : get_exe_path()+"wk_case.txt";
		std::ifstream cs(path, std::ios::in);
		if(!cs.good()) { print_info("FAIL: cannot read case file "+path); return; }
		const string cfg((std::istreambuf_iterator<char>(cs)), std::istreambuf_iterator<char>());
		for(const string& line : split_regex(cfg, "\\s*\\n\\s*")) {
			const vector<string> kv = split_regex(trim(line), "\\s*=\\s*");
			if(kv.size()!=2u) continue;
			if(kv[0]=="b0") b0 = to_float(kv[1]);
			if(kv[0]=="a_b") a_b = to_float(kv[1]);
			if(kv[0]=="V") V = to_float(kv[1]);
			if(kv[0]=="re_gamma") re_gamma = to_float(kv[1]);
			if(kv[0]=="lx_b") lx_b = to_float(kv[1]);
			if(kv[0]=="ly_b") ly_b = to_float(kv[1]);
			if(kv[0]=="lz_b") lz_b = to_float(kv[1]);
			if(kv[0]=="amp") amp = to_float(kv[1]);
			if(kv[0]=="theta_deg") theta_deg = to_float(kv[1]);
			if(kv[0]=="t_end") t_end = to_float(kv[1]);
			if(kv[0]=="track_every") track_every = to_float(kv[1]);
			if(kv[0]=="snap_every") snap_every = to_float(kv[1]);
			if(kv[0]=="snap_from") snap_from = to_float(kv[1]);
			if(kv[0]=="max_seconds") max_seconds = to_float(kv[1]);
			if(kv[0]=="vel_every") vel_every = to_float(kv[1]);
			if(kv[0]=="state_every") state_every = to_float(kv[1]);
			if(kv[0]=="block_seconds") block_seconds = to_float(kv[1]);
			if(kv[0]=="vel_box") { const vector<string> r = split_regex(kv[1], "\\s*\\|\\s*"); if(r.size()==6u) for(int i=0; i<6; i++) vb[i] = to_uint(r[i]); }
			if(kv[0]=="out_dir") out_dir = kv[1];
		}
	}
	if(out_dir.back()!='/') out_dir += "/";
	const uint3 lbm_N = uint3(to_uint(lx_b*b0), to_uint(ly_b*b0), to_uint(lz_b*b0));
	const double G = 2.0*PI_D*(double)b0*(double)V; // circulation: V is the sink speed of an isolated pair, G/(2 pi b0)
	const double a = (double)a_b*(double)b0;
	const float lbm_nu = (float)(G/(double)re_gamma);
	const double Ly = (double)lbm_N.y, Lz = (double)lbm_N.z, Lx = (double)lbm_N.x;
	const double V_row = G/(2.0*Ly)/tan(PI_D*(double)b0/Ly); // sink speed of the y-periodic row of pairs (z images negligible)
	const ulong T_unit = to_ulong((float)b0/V); // steps per t* = t G/(2 pi b0^2)
	const ulong T = to_ulong(t_end*(float)T_unit);
	const double vmax = 0.6382*G/(2.0*PI_D*a); // Lamb-Oseen peak swirl
	const double q_ref = 0.25*(G/(PI_D*a*a))*(G/(PI_D*a*a)); // Q at the core centre, (omega_0/2)^2
	print_info("grid "+to_string(lbm_N.x)+"x"+to_string(lbm_N.y)+"x"+to_string(lbm_N.z)+" = "+to_string((double)lbm_N.x*lbm_N.y*lbm_N.z/1E6, 2u)+" M cells, b0 "+to_string(b0, 1u)+", a "+to_string((float)a, 2u)
	           +", Gamma "+to_string((float)G, 5u)+", Re_Gamma "+to_string(re_gamma, 0u)+", nu "+to_string(lbm_nu, 7u)+", tau "+to_string(3.0f*lbm_nu+0.5f, 6u)+", V_row "+to_string((float)V_row, 6u)
	           +", peak swirl "+to_string((float)vmax, 4u)+", one t* = "+to_string(T_unit)+" steps, run "+to_string(T)+" steps");

	LBM lbm(lbm_N, lbm_nu);
	const uint Nx=lbm.get_Nx(), Ny=lbm.get_Ny(), Nz=lbm.get_Nz();
	const ulong N = lbm.get_N();
	const double y0 = 0.5*(double)(Ny-1u), z0 = 0.5*(double)(Nz-1u);
	const double th = (double)theta_deg*PI_D/180.0, A = (double)amp*(double)b0;
	// radial pressure of one Lamb-Oseen vortex, p(r) = -int_r^inf u^2/s ds (rho = 1), tabulated to 12 a
	const int NP = 4096; const double rmax = 12.0*a, dr = rmax/(double)NP;
	vector<double> ptab(NP+1, 0.0);
	for(int i=NP-1; i>=0; i--) { const double s = ((double)i+0.5)*dr; const double u = G/(2.0*PI_D*s)*(1.0-exp(-s*s/(a*a))); ptab[i] = ptab[i+1]-u*u/s*dr; }
	auto p_lo = [&](const double r) { const double f = r/dr; const int i = (int)f; return i>=NP ? 0.0 : ptab[i]+(ptab[i+1]-ptab[i])*(f-(double)i); };
	parallel_for(N, [&](ulong n) {
		uint x=0u, y=0u, z=0u; lbm.coordinates(n, x, y, z);
		const double c = cos(2.0*PI_D*(double)x/Lx);
		const double yv[2] = { y0-0.5*(double)b0+A*cos(th)*c, y0+0.5*(double)b0-A*cos(th)*c }; // left, right
		const double zv[2] = { z0-A*sin(th)*c, z0-A*sin(th)*c };
		const double gv[2] = { -G, G };
		const cd zeta((double)y, (double)z);
		cd w(0.0, 0.0); double rho = 1.0;
		for(int j=0; j<2; j++) {
			for(int k=-2; k<=2; k++) {
				const cd d = zeta-cd(yv[j], zv[j]+(double)k*Lz);
				w += gv[j]/(cd(0.0, 2.0)*Ly)/tan(PI_D*d/Ly);
			}
			// nearest image: replace the point vortex by a Lamb-Oseen vortex
			double dy = (double)y-yv[j], dz = (double)z-zv[j];
			dy -= Ly*round(dy/Ly); dz -= Lz*round(dz/Lz);
			const double r2 = dy*dy+dz*dz;
			if(r2>1E-12) { const double f = -gv[j]/(2.0*PI_D*r2)*exp(-r2/(a*a)); w += cd(f*(-dz), -f*dy); } // w = u_y - i u_z
			rho += 3.0*p_lo(sqrt(r2)); // p = rho/3 in lattice units
		}
		lbm.rho[n] = (float)rho;
		lbm.u.x[n] = 0.0f;
		lbm.u.y[n] = (float)w.real();
		lbm.u.z[n] = (float)(-w.imag()+V_row);
	});
	ulong t_base = 0ull, ex = 0ull; const string rs = st_latest(out_dir, N, t_base, ex); if(rs!="") { st_read(rs, lbm); print_info("RESTART "+rs+" step "+to_string(t_base)); }
	double muy = 0.0, muz = 0.0, umax = 0.0;
	for(ulong n=0ull; n<N; n++) { muy += lbm.u.y[n]; muz += lbm.u.z[n]; umax = fmax(umax, sqrt(sq((double)lbm.u.y[n])+sq((double)lbm.u.z[n]-V_row))); }
	muy /= (double)N; muz /= (double)N;
	print_info("initial field: mean u_y "+to_string((float)muy, 7u)+", mean u_z "+to_string((float)muz, 7u)+" (frame "+to_string((float)V_row, 6u)+"), max swirl "+to_string((float)umax, 5u)+"; setup "+to_string(seconds_since(t_start), 1u)+" s");
	{
		create_folder(out_dir+"frame.txt");
		std::ofstream f(out_dir+"frame.txt", std::ios::out);
		f << "Nx " << Nx << "\nNy " << Ny << "\nNz " << Nz << "\nb0 " << b0 << "\na " << a << "\nGamma " << G << "\nV " << V << "\nV_row " << V_row << "\nre_gamma " << re_gamma
		  << "\nlbm_nu " << lbm_nu << "\nsteps_per_tstar " << T_unit << "\nsteps " << T << "\namp " << amp << "\ntheta_deg " << theta_deg << "\ny0 " << y0 << "\nz0 " << z0
		  << "\ntrack_every " << track_every << "\nsnap_every " << snap_every << "\nsnap_from " << snap_from << "\nq_ref " << q_ref << "\nspeed_ref " << 1.25*vmax
		  << "\nmean_uy0 " << muy << "\nmean_uz0 " << muz << "\n";
	}
	std::ofstream tr(out_dir+"track.bin", std::ios::binary|(t_base>0ull ? std::ios::app : std::ios::out));
	if(t_base==0ull) write_header(tr, "WKTR1 "+to_string(Nx)+" 8");
	vector<float> rec(1u+8u*Nx);
	const ulong dT_tr = max(1ull, to_ulong(track_every)), dT_sn = max(1ull, to_ulong(vel_every)), T_sn0 = 0ull, dT_st = max(1ull, to_ulong(state_every)); uint k_state = rs==out_dir+"state_0.bin" ? 1u : 0u;
	const ulong sxy = (ulong)Nx*(ulong)Ny;
	lbm.run(0u, T);
	const auto t_loop = std::chrono::steady_clock::now();
	double t_io = 0.0; uint k_snap = 0u;
	while(true) {
		const ulong now = t_base+lbm.get_t(); const bool first = t_base>0ull&&now==t_base; // the first record after a restart was written by the block before
		const bool do_tr = !first&&now%dT_tr==0ull, do_sn = !first&&vb[1]>vb[0]&&now%dT_sn==0ull, do_sn_old = false&&now>=T_sn0&&(now-T_sn0)%dT_sn==0ull;
		if(do_tr||do_sn) {
			const auto t0 = std::chrono::steady_clock::now();
			lbm.u.read_from_device();
			const float* ux = lbm.lbm_domain[0]->u.data(); const float* uy = ux+N; const float* uz = ux+2ull*N;
			auto idx = [&](const uint x, const uint y, const uint z) { return (ulong)x+((ulong)y+(ulong)z*(ulong)Ny)*(ulong)Nx; };
			if(do_tr) {
				rec[0] = (float)now;
				parallel_for(Nx, [&](uint x) {
					double g[2] = {0,0}, wm[2] = {0,0};
					vector<float> om((ulong)Ny*Nz);
					for(uint z=0u; z<Nz; z++) for(uint y=0u; y<Ny; y++) {
						const uint yp=(y+1u)%Ny, ym=(y+Ny-1u)%Ny, zp=(z+1u)%Nz, zm=(z+Nz-1u)%Nz;
						const float o = 0.5f*((uz[idx(x,yp,z)]-uz[idx(x,ym,z)])-(uy[idx(x,y,zp)]-uy[idx(x,y,zm)]));
						om[(ulong)y+(ulong)z*Ny] = o;
						const int h = y<Ny/2u ? 0 : 1;
						g[h] += o;
						const double s = h==0 ? -o : o; // sign-corrected: left core is negative
						if(s>wm[h]) wm[h] = s;
					}
					double sw[2] = {0,0}, sy[2] = {0,0}, sz[2] = {0,0};
					for(uint z=0u; z<Nz; z++) for(uint y=0u; y<Ny; y++) {
						const int h = y<Ny/2u ? 0 : 1;
						const double s = (h==0 ? -1.0 : 1.0)*(double)om[(ulong)y+(ulong)z*Ny]-0.2*wm[h];
						if(s<=0.0) continue;
						sw[h] += s; sy[h] += s*(double)y; sz[h] += s*(double)z;
					}
					float* r = rec.data()+1u+8u*x;
					r[0] = (float)g[0]; r[1] = (float)g[1];
					r[2] = sw[0]>0.0 ? (float)(sy[0]/sw[0]) : -1.0f; r[3] = sw[0]>0.0 ? (float)(sz[0]/sw[0]) : -1.0f;
					r[4] = sw[1]>0.0 ? (float)(sy[1]/sw[1]) : -1.0f; r[5] = sw[1]>0.0 ? (float)(sz[1]/sw[1]) : -1.0f;
					r[6] = (float)wm[0]; r[7] = (float)wm[1];
				});
				tr.write((const char*)rec.data(), (std::streamsize)(rec.size()*sizeof(float))); tr.flush();
				bool bad = false; for(uint x=0u; x<Nx; x++) if(!(rec[1u+8u*x]==rec[1u+8u*x])) bad = true;
				if(bad) { tr.close(); print_info("FAIL: NaN at step "+to_string(now)); return; }
			}
			if(do_sn) {
				char vn[64]; snprintf(vn, sizeof(vn), "vel/u_%06llu.bin", (unsigned long long)now); vel_write(out_dir+vn, lbm, vb, now); k_snap++;
			}
			if(false) {
				vector<uchar> q8(N), s8(N);
				parallel_for(Nz, [&](uint z) {
					for(uint y=0u; y<Ny; y++) for(uint x=0u; x<Nx; x++) {
						const ulong n = idx(x, y, z);
						const float vz = uz[n]-(float)V_row; // lab frame: still air far away
						s8[n] = (uchar)clamp((int)lrintf(sqrt(ux[n]*ux[n]+uy[n]*uy[n]+vz*vz)/(float)(1.25*vmax)*255.0f), 0, 255);
						const ulong xp=idx((x+1u)%Nx,y,z), xm=idx((x+Nx-1u)%Nx,y,z), yp=idx(x,(y+1u)%Ny,z), ym=idx(x,(y+Ny-1u)%Ny,z), zp=idx(x,y,(z+1u)%Nz), zm=idx(x,y,(z+Nz-1u)%Nz);
						const float dxx=0.5f*(ux[xp]-ux[xm]), dxy=0.5f*(ux[yp]-ux[ym]), dxz=0.5f*(ux[zp]-ux[zm]); // d(ux)/dx, d(ux)/dy, d(ux)/dz
						const float dyx=0.5f*(uy[xp]-uy[xm]), dyy=0.5f*(uy[yp]-uy[ym]), dyz=0.5f*(uy[zp]-uy[zm]);
						const float dzx=0.5f*(uz[xp]-uz[xm]), dzy=0.5f*(uz[yp]-uz[ym]), dzz=0.5f*(uz[zp]-uz[zm]);
						const float om2 = sq(dzy-dyz)+sq(dxz-dzx)+sq(dyx-dxy);
						const float ss = sq(dxx)+sq(dyy)+sq(dzz)+0.5f*(sq(dxy+dyx)+sq(dxz+dzx)+sq(dyz+dzy));
						const float Q = 0.25f*om2-0.5f*ss;
						const float qn = sqrt(fabs(Q)/(float)q_ref);
						q8[n] = (uchar)clamp((int)lrintf(128.0f+127.0f*(Q>=0.0f ? qn : -qn)), 1, 255);
					}
				});
				char name[64];
				snprintf(name, sizeof(name), "qs/qs_%04u.bin", k_snap);
				create_folder(out_dir+name);
				std::ofstream out(out_dir+name+string(".part"), std::ios::out|std::ios::binary);
				write_header(out, "WKQS1 "+to_string(Nx)+" "+to_string(Ny)+" "+to_string(Nz)+" "+to_string(now)+" "+to_string((float)q_ref, 9u)+" "+to_string((float)(1.25*vmax), 6u)+" sqrtQ");
				out.write((const char*)q8.data(), (std::streamsize)N); out.write((const char*)s8.data(), (std::streamsize)N);
				out.close(); std::rename((out_dir+name+string(".part")).c_str(), (out_dir+name).c_str());
				k_snap++;
			}
			t_io += seconds_since(t0);
		}
		if(now>=T) break;
		const bool stop = seconds_since(t_start)>block_seconds;
		if(!first&&(stop||now%dT_st==0ull)&&now>0ull) { st_write(out_dir+"state_"+to_string(k_state)+".bin", lbm, now, 0ull); k_state = 1u-k_state; }
		if(stop) { tr.close(); std::ofstream(out_dir+"BLOCK_END") << now << "\n"; print_info("BLOCK_END step "+to_string(now)); return; }
		if(max_seconds>0.0f&&seconds_since(t_loop)>max_seconds) { tr.close(); print_info("FAIL: wall-clock limit at step "+to_string(now)); return; }
		ulong next = min(T, (now/dT_tr+1ull)*dT_tr);
		if(now+1ull>T_sn0) { const ulong ns = now<T_sn0 ? T_sn0 : T_sn0+((now-T_sn0)/dT_sn+1ull)*dT_sn; next = min(next, ns); }
		else next = min(next, T_sn0);
		next = min(next, (now/dT_st+1ull)*dT_st);
		lbm.run(next-now, T);
	}
	tr.close();
	const double wall = seconds_since(t_loop);
	print_info("TIMING "+to_string(wall, 1u)+" s, io "+to_string(t_io, 1u)+" s, "+to_string(k_snap)+" snapshots, "+to_string((double)N*(double)T/fmax(wall-t_io, 1.0)/1E6, 0u)+" MLUPs");
	std::ofstream done(out_dir+"SOLVER_DONE", std::ios::out); done << k_snap << " " << T << "\n"; done.close();
	print_info("done");
}
