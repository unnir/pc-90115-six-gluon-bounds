// Emit the exact input matrices used by additions.cpp for an independent audit.
#include "../submission/chart.hpp"

using namespace cert;
void emit(Sample kind, unsigned seed, int count) {
    Sequence seq(seed);
    for (int i = 0; i < count; ++i) {
        Mat a = sample(seq, kind);
        for (auto &row : a) for (Entry x : row) cout << int(x) << ' ';
        cout << '\n';
    }
}
int main() {
    emit(Sample::zero135, 91, 400);
    emit(Sample::ordinary, 98, 50);
    emit(Sample::zero124, 192, 400);
    emit(Sample::ordinary, 199, 50);
    emit(Sample::pole, 716, 110);
    emit(Sample::pole, 117, 400);
    emit(Sample::ordinary, 501, 120);
}
