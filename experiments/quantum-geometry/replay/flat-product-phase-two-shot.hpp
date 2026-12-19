// Candidate kernels use one transport of radius r per fixture.
// Derivatives propose transports. The complete continuation is then scored.
#ifndef LAST_Z
#define LAST_Z 1
#endif

namespace final_two {
constexpr int actions=5, fixtures=16;
using Weights = std::array<double,fixtures>;
constexpr int group_count(int action) { return action == 0 ? 5 : 3; }
constexpr int edge(int action, int group) {
    return action == 0 ? (group-1)/2 : action+1;
}
int class_sign(int f) {
    return ((f ^ (f>>1) ^ (f>>2) ^ (f>>3)) & 1) ? -1 : 1;
}
int mark_bits(int f) { return fixture_signs(f & 7) | ((f & 8) << 2); }
int nominal_units(int action, int group, int f) {
    if (group == 0) return action==0 ? 85 : 105;
    return ((mark_bits(f)>>edge(action,group))&1) == ((group-1)&1) ? 14 : 6;
}
struct Model {
    double p[actions][5][fixtures]{};
    int sign[fixtures]{};
    int bits[fixtures]{};
    Model() {
        for (int f=0;f<fixtures;++f) {
            sign[f]=class_sign(f);
            bits[f]=mark_bits(f);
            for (int a=0;a<actions;++a)
                for (int j=0;j<group_count(a);++j)
                    p[a][j][f]=double(nominal_units(a,j,f))/125;
        }
    }
};
const Model model;
struct Terminal {
    double value;
    int action;
    unsigned signs;
};

Terminal continuation(const Weights& w, double radius) {
    double mass=0, category=0;
    std::array<double,6> plus{};
    for (int f=0;f<fixtures;++f) {
        const double signed_weight = w[f]*model.sign[f];
        mass += w[f];
        category += signed_weight;
        for (int e=0;e<6;++e)
            if ((model.bits[f] & (1<<e)) == 0) plus[e] += signed_weight;
    }
    std::array<double,6> left{}, right{}, information{};
    for (int e=0;e<6;++e) {
        left[e] = 6*category+8*plus[e];
        right[e] = 14*category-8*plus[e];
        information[e] = std::abs(left[e])+std::abs(right[e]);
    }
    Terminal best{std::abs(category),-1, unsigned(category<0)};
    for (int a=0;a<actions;++a) {
        const int e=edge(a,1);
        const double numerator = (a==0?85:105)*std::abs(category)
            + information[e] + (a==0?information[1]:0);
        const double value = numerator/125 - (2*radius)*mass;
        if (value>best.value) {
            const unsigned signs = unsigned(category<0) |
                (unsigned(left[e]<0)<<1) | (unsigned(right[e]<0)<<2) |
                (a==0 ? (unsigned(left[1]<0)<<3)|(unsigned(right[1]<0)<<4) : 0);
            best={value,a,signs};
        }
    }
    return best;
}

double gradient(const Terminal& terminal, int f, double radius) {
    if (terminal.action<0) return model.sign[f]*(terminal.signs? -1:1);
    int sum=0;
    for (int k=0;k<group_count(terminal.action);++k)
        sum += ((terminal.signs & (1u<<k))?-1:1)*nominal_units(terminal.action,k,f);
    return model.sign[f]*double(sum)/125-2*radius;
}

double alternative(const Weights& prior, int action, double radius) {
    if (action<0) return continuation(prior,radius).value;
    const int groups=group_count(action);
    std::array<Weights,5> base{};
    double best=0;
    for (int j=0;j<groups;++j) {
        for (int f=0;f<fixtures;++f) {
            const bool agrees=(nominal_units(action,j,f)==14);
            const double shift = j==0 ? 0 : (agrees?-1:1)*radius/(action==0?2:1);
            base[j][f]=model.p[action][j][f]+shift;
        }
        Weights posterior{};
        for (int f=0;f<fixtures;++f) posterior[f]=prior[f]*base[j][f];
        best += continuation(posterior,radius).value;
    }
    // Each iterate is an explicit convex combination of legal rows.
    // Iteration begins at balanced raw readout, with no disclosure on this branch.
    for (int iteration=0;iteration<2;++iteration) {
        std::array<Terminal,5> terminal{};
        for (int j=0;j<groups;++j) {
            Weights posterior{};
            for (int f=0;f<fixtures;++f) posterior[f]=prior[f]*base[j][f];
            terminal[j]=continuation(posterior,radius);
        }
        std::array<Weights,5> extreme{};
        for (int f=0;f<fixtures;++f) {
            int lo=0,hi=0;
            double least=gradient(terminal[0],f,radius), most=least;
            for (int j=1;j<groups;++j) {
                const double g=gradient(terminal[j],f,radius);
                if (g<least) {lo=j;least=g;}
                if (g>most) {hi=j;most=g;}
            }
            for (int j=0;j<groups;++j)
                extreme[j][f]=model.p[action][j][f]+(int(j==lo)-int(j==hi))*radius;
        }
        double picked=best;
        double picked_fraction=0;
        for (double fraction : {1.0, 0.5, 0.25}) {
            double value=0;
            for (int j=0;j<groups;++j) {
                Weights posterior{};
                for (int f=0;f<fixtures;++f)
                    posterior[f]=prior[f]*((1-fraction)*base[j][f]+fraction*extreme[j][f]);
                value += continuation(posterior,radius).value;
            }
            if (value<picked) { picked=value; picked_fraction=fraction; }
        }
        if (picked_fraction==0) break;
        for (int j=0;j<groups;++j)
            for (int f=0;f<fixtures;++f)
                base[j][f]=(1-picked_fraction)*base[j][f]+picked_fraction*extreme[j][f];
        best=picked;
    }
    return best;
}
}
