from pathlib import Path

src = Path("parent.cpp").read_text()
def replace(old, new):
    global src
    assert src.count(old)==1, old
    src=src.replace(old,new)

replace("int main(int argc, char** argv) {", '#include "two-shot.hpp"\n\nint main(int argc, char** argv) {')
replace("    unsigned impossible = 0;", """    std::array<std::array<double,2>,zstates> z_prior{};
    for (int z=0; z<=zcap; ++z) {
        const auto sum = ph[5][z]+pl[5][z];
        z_prior[z]={rounded(ph[5][z],sum),rounded(pl[5][z],sum)};
    }
    std::vector<std::array<double, (LAST_Z+1)*6>> alternatives(count);
    unsigned impossible = 0;""")
replace("        cpp_int mass = 0, category = 0;", "        cpp_int mass = 0, category = 0;\n        std::array<cpp_int,8> likelihoods{};")
replace("            mass += likelihood;", "            likelihoods[f] = likelihood;\n            mass += likelihood;")
replace("        const auto abs_class = absolute(category);", """        const auto abs_class = absolute(category);
        std::array<double,8> geometry_prior{};
        for (int f=0;f<8;++f) geometry_prior[f]=rounded(likelihoods[f],mass);
        for (int z=0; z<=std::min(LAST_Z,zcap); ++z) {
            final_two::Weights prior{};
            for (int f=0;f<16;++f) prior[f]=geometry_prior[f&7]*z_prior[z][f>>3];
            for (int a=-1;a<5;++a)
                alternatives[id][z*6+a+1]=final_two::alternative(prior,a,tv);
        }""")
replace("    for (int h = 2; h <= horizon; ++h) {", """    for (int h = 2; h <= horizon; ++h) {
        u64 improved=0;""")
replace("        #pragma omp parallel\n", "        #pragma omp parallel reduction(+:improved)\n")
replace("""                const double best = std::max({0.0,
                    (step(0)+step(1))+(step(2)+step(3)),
                    step(4)+step(5), step(6)+step(7), step(8)+step(9), z_gain});
                next_base[z] = value + best;""", """                if (h==2 && z<=LAST_Z) {
                    const std::array<double,6> branch{0.0, (step(0)+step(1))+(step(2)+step(3)),
                        step(4)+step(5), step(6)+step(7), step(8)+step(9), z_gain};
                    double best=0, inherited=0;
                    for (int a=0;a<6;++a) {
                        const double selected=value+branch[a];
                        inherited=std::max(inherited,selected);
                        best=std::max(best,std::min(selected,alternatives[id][z*6+a]));
                    }
                    improved += best+1e-12<inherited;
                    next_base[z]=best;
                } else {
                    const double best = std::max({0.0,
                        (step(0)+step(1))+(step(2)+step(3)),
                        step(4)+step(5), step(6)+step(7), step(8)+step(9), z_gain});
                    next_base[z] = value + best;
                }""")
replace("        old.swap(next);", """        old.swap(next);
        if (h==2) {
            std::cout << "two_shot=1 last_z=" << LAST_Z << " improvement_count=" << improved << std::endl;
            decltype(alternatives)().swap(alternatives);
        }""")
Path("two-shot.cpp").write_text(src)
