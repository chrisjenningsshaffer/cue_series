def prodmake(c, N):
    """c[0]=1 series in x; return a[n] with series = prod (1-x^n)^{a_n} up to N"""
    import math
    b = [0]*(N+1)
    # log derivative approach
    # c = prod (1-x^n)^{a_n}; x c'/c = -sum_n n a_n x^n/(1-x^n)
    # compute d = x c'/c
    c = c[:N+1]
    inv = [0]*(N+1); inv[0]=1
    for n in range(1,N+1):
        inv[n] = -sum(c[k]*inv[n-k] for k in range(1,n+1))
    xc = [n*c[n] for n in range(N+1)]
    d = [sum(xc[k]*inv[n-k] for k in range(n+1)) for n in range(N+1)]
    # d_n = -sum_{m|n} m a_m
    a = [0]*(N+1)
    for n in range(1,N+1):
        s = -d[n] - sum(m*a[m] for m in range(1,n) if n % m == 0)
        assert s % n == 0, (n, s)
        a[n] = s//n
    return a
