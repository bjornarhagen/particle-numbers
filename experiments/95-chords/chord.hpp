// Included inside the staged 72 translation unit after dot, Z and legacy_chord2.
// Compute the displacement first. Endpoint decisions then use its projection.
static double chord2(Z a, Z b) {
    const Z direction=b-a;
    const double start=dot(a,direction);
    if (start>=0) return std::norm(a);
    if (dot(b,direction)<=0) return std::norm(b);
    const double t=-start/std::norm(direction);
    return std::norm(a+t*direction);
}

extern "C" void distances(int count, const Z* endpoints, double* results) {
    for (int j=0; j<count; ++j) {
        const Z a=endpoints[2*j], b=endpoints[2*j+1];
        results[2*j]=std::sqrt(legacy_chord2(a,b));
        results[2*j+1]=std::sqrt(chord2(a,b));
    }
}

static void record_chord(double* out, double value, int t, int j, Z a, Z b) {
    if (value<out[0]) {
        const double row[]={value,double(t),double(j),a.real(),a.imag(),b.real(),b.imag()};
        std::copy(row,row+7,out);
    }
}
