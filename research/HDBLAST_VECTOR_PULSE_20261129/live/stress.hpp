// Raw wall-frame sums over all currently present equal-weight particles.
// t, n, sum gamma, max gamma, six independent sums p_i p_j/gamma.
void write_stress(std::ofstream& stream,double t,double a,const std::vector<Particle>& p,size_t n) {
    std::array<double,10> row={t,static_cast<double>(n)};
    for (size_t i=0;i<n;++i) {
        const V u=(1./a)*p[i].u;
        const double g=energy(1.,u);
        row[2]+=g; row[3]=std::max(row[3],g);
        row[4]+=u.x*u.x/g; row[5]+=u.y*u.y/g; row[6]+=u.z*u.z/g;
        row[7]+=u.x*u.y/g; row[8]+=u.x*u.z/g; row[9]+=u.y*u.z/g;
    }
    stream.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
    if(!stream) throw std::runtime_error("Incomplete stress trace");
}
