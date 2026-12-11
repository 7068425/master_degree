import galois

# 1. 定义有限域并生成序列
GF = galois.GF(2)  # 在 GF(2) 上
y = GF([0, 0, 1, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 1, 0, 0]) # 线性循环序列

# 2. 调用函数
# 默认返回特征多项式 (Poly 对象)
c = galois.berlekamp_massey(y)
print(c)

# 看看它对应的 Fibonacci LFSR 长什么样
lfsr = galois.berlekamp_massey(y, output="fibonacci")
print(lfsr)

z = lfsr.step(len(y)) # 再次生成与输入等长的序列
print(z)              # 应该与原序列 y 完全一致

# 指定 output 参数，返回不同的对象
lfsr_fib = galois.berlekamp_massey(y, output="fibonacci") # 返回 FLFSR 对象
lfsr_galois = galois.berlekamp_massey(y, output="galois") # 返回 GLFSR 对象
'''
'''
GF = galois.GF(7)
y = GF([5, 5, 1, 3, 1, 4, 6, 6, 5, 5])

a=galois.berlekamp_massey(y) # 返回 c(x)
print(a)


'''
# 定义域和输入序列
GF = galois.GF(7)
y = GF([5, 5, 1, 3, 1, 4, 6, 6, 5, 5])

# 获取 Fibonacci LFSR 对象
lfsr = galois.berlekamp_massey(y, output="fibonacci")

# 打印 LFSR 的初始状态
print(f"初始状态: {lfsr.state}")

# 让 LFSR 生成 10 个数字
generated_sequence = lfsr.step(10)

print(f"生成序列: {generated_sequence}")
print(f"原始序列: {y}")

# 验证两者是否完全一致
assert (generated_sequence == y).all()
print("验证通过！LFSR 完美生成了原序列。")
'''

'''
import numpy as np

# 1. 定义 GF(2^4) 域，因为 15 = 2^4 - 1
GF = galois.GF(2**4)

# 2. 构造 RS(15, 9) 码
# 参数 n=15 表示码字长度，k=9 表示原始信息长度
rs = galois.ReedSolomon(15, 9)
print(f"码字长度 n = {rs.n}, 信息长度 k = {rs.k}, 纠错能力 t = {rs.t}")

# 3. 生成一个长度为 9 的随机原始消息 (属于 GF(16) 域)
message = GF.Random(rs.k)
print(f"\n原始消息: {message}")

# 4. 编码
codeword = rs.encode(message)
print(f"编码后的码字: {codeword}")

# 5. 人为引入错误：RS(15,9) 能纠正 t = (15-9)/2 = 3 个符号错误
# 我们故意修改 3 个符号
received = codeword.copy()
received[0] = received[0] + GF(1)  # 第1个符号加 1
received[5] = received[5] + GF(2)  # 第6个符号加 2
received[10] = received[10] + GF(3) # 第11个符号加 3
print(f"\n引入 3 个错误后的接收码字: {received}")

# 6. 译码
decoded_message, N_errors = rs.decode(received, errors=True)
print(f"\n译码恢复的消息: {decoded_message}")
print(f"纠正的错误符号数量: {N_errors}")

# 7. 验证译码结果是否与原始消息一致
if np.array_equal(message, decoded_message):
    print("\n✅ 译码成功，恢复的消息与原始消息完全一致！")
else:
    print("\n❌ 译码失败，消息不一致。")

'''
