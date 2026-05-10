# MLE 的相合性证明

首先阐述以下条件：

设 $\mathbf{X} = (X_1, \dots, X_n)$ 是来自密度为 $f(x, \theta)$ 的总体的随机样本，满足条件

(1) $\theta \in \Theta$ 是开集 $\subset \mathbb{R}^d$。

(2) **分布是可识别的**：即对于任何 $\theta' \neq \theta$，存在 $x$ 使得 $f(x, \theta') \neq f(x, \theta)$，且 $f>0$ ；

(3) **正则性条件**：$f(\cdot, \theta)$ 的支撑集不依赖于 $\theta$，且 $f(x, \theta)$ 在 $\Theta$ 中关于 $\theta$ 可微；

(4) **内点假设**：真实值 $\theta_0$ 是参数空间 $\Theta$ 的内点。

则似然函数存在一个局部最大值点 $\hat{\theta}_n$，使得 $\hat{\theta}_n \xrightarrow{p} \theta_0$。

---

证明：

注意到，$|\hat{\theta}_n - \theta_0| < \delta \Leftarrow \ell_n(\theta|\mathbf{X}) < \ell_n(\theta_0 | \mathbf{X})，\quad\theta\isin\partial B(\theta_0,\delta)$

记对数似然函数 $\ell_n(\theta|\boldsymbol{x}) = \sum_{i=1}^n \ln f(x_i, \theta)$。我们考虑 $d = 1$。

由 Jensen 不等式有

$$E_{\theta_0} \left[ \ln \frac{f(X, \theta)}{f(X, \theta_0)} \right] \leq \ln \left( E_{\theta_0} \left[ \frac{f(X, \theta)}{f(X, \theta_0)} \right] \right) = 0, \quad \forall \theta \in \Theta ，\theta \not=\theta_0$$

因为等号取得条件为随机变量以概率1为常数，所以由假设条件 (2) 知上式严格不等号成立，即 $E_{\theta_0}[\ell_n(\theta|\boldsymbol{X})]$ 在 $\theta_0$ 处有一个唯一的极大值点。

由条件 (1)，存在 $\delta > 0$ 使得 $\partial B(\theta_0,\delta) \subseteq \Theta \subset \mathbb{R}^d$。定义

$$
\begin{aligned}
A_{n,\delta} &= \{\boldsymbol{X} : \ell_n(\theta_0|\boldsymbol{X}) > \ell_n(\theta |\boldsymbol{X})\}, \theta\isin\partial B(\theta_0,\delta) \\
\end{aligned}
$$

由于 $E_{\theta} \ln \frac{f(X, \theta)}{f(X, \theta_0)} < 0$，即 $E_{\theta_0}[\ell_n(\theta|\boldsymbol{X})] < E_{\theta_0}[\ell_n(\theta_0|\boldsymbol{X})]$。根据强大数定律，

$$
\frac{E_{\theta_0}[\ell_n(\theta_0|\boldsymbol{X})]-E_{\theta_0}[\ell_n(\theta|\boldsymbol{X})]}{n}>0 \quad a.s.\ (n\rightarrow\infty)
$$

也就是说 $P(A_{n,\delta})$ 趋于 1。由条件（3）知道 $f$ 连续，且不在 $B(\theta_0,\delta)$ 边界上取最大值，所以极大值点必在内点中，这证明了以概率为1地 $|\hat{\theta}_n - \theta_0| < \delta$.

若我们将 $f$ 加强到 $f\in C^1(\Theta)$ ，那么序列是强相合的。见 A. Wald的证明。

# MLE的渐近正态证明

补充两个条件：

(5) $f$ 关于 $\theta$ 三次可微，且求导和积分可交换。

(6) $f$ 的三次导数被可积函数 $M(x)$ 控制

对 $\nabla \ell_n(\hat\theta_n)$ 泰勒展开得

$$
\mathbf{0}=\nabla\ell_n(\hat\theta_n)=\nabla\ell_n(\theta_0)+\nabla^2\ell_n(\theta_0)(\hat\theta_n-\theta_0)+\frac{1}{2}\nabla^3\ell_n(\theta_*)(\hat\theta_n-\theta_0,\hat\theta_n-\theta_0)
$$

其中考虑每一个分量的展开，

$$
0=\frac{\partial \ell_n(\theta_0)}{\partial\theta_i}+\left(\nabla\frac{\partial\ell_n(\theta_0)}{\partial\theta_i}\right)^T(\hat\theta_n-\theta_0)+\frac{1}{2}(\hat\theta_n-\theta_0)^T\nabla^2\frac{\partial\ell_n(\theta_*)}{\partial\theta_i}(\hat\theta_n-\theta_0)
$$

其中 $\frac{1}{2}(\hat\theta_n-\theta_0)^T\nabla^2\frac{\partial\ell_n(\theta_*)}{\partial\theta_i}$ 是一个行向量，

$$
\left|\frac{1}{2}(\hat\theta_n-\theta_0)^T\nabla^2\frac{\partial\ell_n(\theta_*)}{\partial\theta_i}\right|\leq \frac{1}{2}|\hat\theta_n-\theta_0|\left|\left|\nabla^2\frac{\partial\ell_n(\theta_*)}{\partial\theta_i}\right|\right|\leq\frac{1}{2}|\hat\theta_n-\theta_0|\left|\nabla^2\frac{\partial\ell_n(\theta_*)}{\partial\theta_i}\right|\\
\leq \frac{d^2}{2}|\hat\theta_n-\theta_0|\sum M(X_i)
$$

这些行向量构成矩阵 $R_n$，

所以结合弱相合性，

$$
\frac{d^2}{2n}|\hat\theta_n-\theta_0|\sum M(x) \xrightarrow{p} \frac{d^2}{2}E[M(X)]\cdot 0 =0
$$

所以 $\frac{R_n}{n} \xrightarrow{p} O$.

所以将上述泰勒展开重写为

$$
\mathbf{0}=\frac{\nabla\ell_n(\theta_0)}{\sqrt{n}}+\frac{1}{n}(\nabla^2\ell_n(\theta_0)+R_n)\sqrt{n}(\hat\theta_n-\theta_0)
$$

由条件(5)计算可得,

$$
I(\theta)=E_\theta\left[(\nabla \ell)^T\right(\nabla \ell)]=-E_\theta[\nabla^2\ell],\ E[\nabla \ell]=0
$$

所以

$$
Cov(\nabla \ell)= I(\theta)
$$

由中心极限定理，

$$
\frac{\nabla\ell_n(\theta_0)}{\sqrt{n}}=\sqrt{n}\left(\frac{\nabla\ell_n(\theta_0)}{n}-0\right)\xrightarrow{L}\mathcal{N}(0,I(\theta_0))
$$

由强大数律，

$$
\frac{1}{n}\nabla^2\ell_n(\theta_0)\rightarrow-I(\theta_0)\quad a.s.
$$

由 Slutsky 引理 （这里$\frac{1}{n}(\nabla^2\ell_n(\theta_0)+R_n)$可逆的概率收敛于1），

$$
\sqrt{n}(\hat\theta_n-\theta_0)=-\left(\frac{1}{n}(\nabla^2\ell_n(\theta_0)+R_n)\right)^{-1}\frac{\nabla\ell_n(\theta_0)}{\sqrt{n}}\xrightarrow{L}\mathcal{N}(0,I^{-1}(\theta_0))
$$
