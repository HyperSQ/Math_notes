# Wald检验

考虑零假设

$$
H_0:\theta=\theta_0
$$

在零假设下MLE $\hat\theta_n$ 应满足渐近正态条件

$$
I^{\frac{1}{2}}(\theta_0)\sqrt{n}(\hat\theta_n-\theta_0)\xrightarrow{L}\mathcal{N}(0,I)
$$

因此构造卡方分布检验统计量

$$
W_n=n(\hat\theta_n-\theta_0)^TI(\theta_0)(\hat\theta_n-\theta_0)\xrightarrow{L} \chi^2_d
$$

如果零假设是一个k维约束

$$
H_0:g(\theta)=0
$$

利用Delta方法，

$$
\sqrt{n}(g(\hat\theta_n)-g(\theta_0))\xrightarrow{L}\mathcal{N}(0,\nabla g(\theta_0)I^{-1}(\theta)(\nabla g(\theta_0))^T)
$$

而且 $g(\theta_0)=0$，$\nabla g(\theta_0)$ 表示 Jacobi 矩阵，

$$
W_n=ng(\hat\theta_n)^T(\nabla g(\hat\theta_n)I^{-1}(\theta_0)(\nabla g(\hat\theta_n))^T)^{-1}g(\hat\theta_n)\xrightarrow{L}\chi^2_k
$$

通常我们用 $-\frac{1}{n}\nabla^2\ell_n$ 估计 $I(\theta_0)$.
