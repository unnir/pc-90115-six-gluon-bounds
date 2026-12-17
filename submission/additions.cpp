// PC-90115. Check the finite parts of the addition bound in the paper.
// Standard C++17. No external libraries or files.
#include "pencil.hpp"

int main() {
    using namespace cert;
    try {
        cout << std::unitbuf;
        Compound four(4);
        cout << "Zero test for 135\n";
        zero_test(four, Sample::zero135, 91);
        cout << "Zero test for 124\n";
        zero_test(four, Sample::zero124, 192);
        cout << "Common pole test\n";
        pole_test(four);
        cout << "PASS  add_sub >= 6 in each tier.\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "FAIL  " << e.what() << '\n';
        return 1;
    }
}
