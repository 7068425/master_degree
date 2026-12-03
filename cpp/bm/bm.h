#pragma once // 防止头文件被重复包含

#include <cstdio>
#include <vector>
#include <iostream>

using namespace std;

namespace BerlekampMassey {
    // 使用 extern 声明全局变量（告诉编译器这些变量在别的地方定义了）
    extern const int mod;
    extern int L, m, b, n;
    extern vector<int> s, C, B;

    // 函数声明
    void init();
    void update(int x);
    void output();
    void output_code_for();
}
