#include "../Query/topk/PTAB/CompressedVector.h"
#include "../Util/Util.h"
#include <iostream>

using namespace std;

int main() {

    long t_begin = Util::get_cur_time();
    CompressedVector::InitialCombinatorial(1000, 10);
    long t_end = Util::get_cur_time();
    cout << "CompressedVector::InitialCombinatorial, used " << t_end - t_begin << "ms." << endl;


    
    for (int t_num = 2; t_num <= 16; t_num *= 2) {
        t_begin = Util::get_cur_time();
        CompressedVector::InitialCombinatorial_parallel(1000, 10, t_num);
        t_end = Util::get_cur_time();

        cout << "CompressedVector::InitialCombinatorial, t_num = " << t_num << ", used " << t_end - t_begin << "ms." << endl;
    }

    return 0;
}