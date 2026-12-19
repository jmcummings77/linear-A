"""Independent GMRES fixtures and upwind advection–diffusion assembly."""
import math
from reference import ensure
from sparse_reference import csr, dense_csr, multiply, norm, check_solver, true_residual, unpack_solver


def transport(size,contrast=0,diffusivity=1.0,speed=4.0,angle=30.0):
    a=diffusion_scaled(size,contrast,diffusivity)
    vx=speed*math.cos(math.radians(angle))/(size+1)
    vy=speed*math.sin(math.radians(angle))/(size+1)
    rp,ci,values=[0],[],[]
    for i in range(size*size):
        y,x=divmod(i,size);entries={a['indices'][p]:a['values'][p] for p in range(a['offsets'][i],a['offsets'][i+1])}
        for component,dy,dx in [(vx,0,-1 if vx>=0 else 1),(vy,-1 if vy>=0 else 1,0)]:
            weight=abs(component);entries[i]+=weight;yy,xx=y+dy,x+dx
            if 0<=yy<size and 0<=xx<size:
                j=yy*size+xx;entries[j]=entries.get(j,0)-weight
        for j,value in sorted(entries.items()):ci.append(j);values.append(value)
        rp.append(len(values))
    return csr(size*size,size*size,rp,ci,values)


def diffusion_scaled(size,contrast,diffusivity):
    from sparse_reference import diffusion
    a=diffusion(size,contrast);a['values']=[v*diffusivity for v in a['values']];return a


def dense_solve(a,b):
    """Small partial-pivot elimination oracle, separate from every sparse algorithm."""
    n=a['rows'];rows=[[0.0]*n+[b[i]] for i in range(n)]
    for i in range(n):
        for p in range(a['offsets'][i],a['offsets'][i+1]):rows[i][a['indices'][p]]=a['values'][p]
    for k in range(n):
        pivot=max(range(k,n),key=lambda i:abs(rows[i][k]));rows[k],rows[pivot]=rows[pivot],rows[k]
        if rows[k][k]==0:raise ValueError('singular oracle matrix')
        for i in range(k+1,n):
            factor=rows[i][k]/rows[k][k]
            for j in range(k+1,n+1):rows[i][j]-=factor*rows[k][j]
    x=[0.0]*n
    for i in range(n-1,-1,-1):x[i]=(rows[i][n]-sum(rows[i][j]*x[j] for j in range(i+1,n)))/rows[i][i]
    return x


def fixtures():
    cases=[]
    def add(name,a,b,expected=None,reason='converged',invalid=False,analytic_steps=None,**options):
        cases.append(dict(name='GMRES '+name,a=a,b=b,op='gmres',expected=expected,reason=reason,invalid=invalid,
                          analytic_steps=analytic_steps,
                          options={**dict(restart=3,rtol=1e-10,atol=0,limit=100,jacobi=0,capture=1),**options}))
    a=dense_csr([[3,1],[0,2]])
    add('nonsymmetric analytic',a,[5,4],expected=[1,2])
    add('right Jacobi',a,[5,4],expected=[1,2],jacobi=1)
    add('restart one',a,[5,4],expected=[1,2],restart=1)
    add('partial last cycle',dense_csr([[4,1,0],[0,3,1],[1,0,2]]),[1,2,3],reason='iteration_limit',restart=2,limit=3)
    add('no iterations',a,[5,4],reason='iteration_limit',limit=0)
    add('absolute stop',a,[1e-12,0],expected=[0,0],atol=1e-11)
    add('zero RHS',a,[0,0],expected=[0,0])
    add('empty',csr(0,0,[0],[],[]),[],expected=[])
    add('no capture',a,[5,4],expected=[1,2],capture=0)
    add('large restart capped by dimension',a,[5,4],expected=[1,2],restart=1024)
    add('happy breakdown identity',dense_csr([[1,0],[0,1]]),[2,-3],expected=[2,-3])
    add('negative Jacobi diagonal',dense_csr([[-2,1],[0,3]]),[0,6],expected=[1,2],jacobi=1)
    rotation=dense_csr([[0,-1],[1,0]])
    add('rotation indefinite',rotation,[-2,1],expected=[1,2],restart=2)
    add('restart stagnation',rotation,[1,0],reason='stagnation',restart=1)
    add('zero operator breakdown',dense_csr([[0,0],[0,0]]),[1,2],reason='breakdown')
    add('singular inconsistent',dense_csr([[1,0],[0,0]]),[0,1],reason='breakdown')
    add('false happy breakdown',dense_csr([[1,0],[0,0]]),[1,1],reason='breakdown')
    add('tiny RHS',dense_csr([[1]]),[1e-200],expected=[1e-200])
    add('nonfinite product',dense_csr([[1.7e308,1.7e308],[1.7e308,1.7e308]]),[1,1],reason='nonfinite')
    add('nonfinite update without frames', dense_csr([[1e-308]]), [2], reason='nonfinite', expected=[0], capture=0)
    add('preconditioner overflow',dense_csr([[1e-320]]),[1],jacobi=1,reason='nonfinite')
    add('missing Jacobi diagonal',rotation,[1,2],jacobi=1,invalid=True)
    add('zero Jacobi diagonal',csr(1,1,[0,1],[0],[0]),[1],jacobi=1,invalid=True)
    add('rectangular',csr(1,2,[0,1],[0],[1]),[1],invalid=True)
    for key,value in [('restart',0),('restart',1025),('rtol',-1),('rtol',1),('atol',-1),('limit',100001)]:add('invalid '+key+str(value),a,[5,4],invalid=True,**{key:value})
    for restart in [2,5]:
        for jacobi in [0,1]:
            a=transport(3,1,.2,3,35);truth=[math.sin(i+1) for i in range(9)];b=multiply(a,truth)
            reference=dense_solve(a,b)
            ensure(max(abs(x-y) for x,y in zip(reference,truth))<1e-12, 'incorrect transport oracle')
            add('transport restart %d Jacobi %d'%(restart,jacobi),a,b,expected=reference,restart=restart,jacobi=jacobi,limit=300)

    # B = I + s*N, N = [[0,2],[0,0]], has the same eigenvalues as I,
    # but for b=e2 the one-step least-squares solution is e2/(1+4*s*s).
    # These closed forms exercise nonnormality without depending on an eigensolver
    # or another GMRES implementation. A = B*diag(1,8) recovers B under right Jacobi.
    add('same spectrum normal identity',dense_csr([[1,0],[0,1]]),[0,1],expected=[0,1],
        restart=2,limit=2,analytic_steps=dict(iterates=[[0,0],[0,1]],residuals=[1,0]))
    for strength in [.25,1,4]:
        coupling=2*strength;denominator=1+coupling*coupling
        second_denominator=coupling**4-coupling*coupling+1
        first_residual=coupling/math.sqrt(denominator)
        # For s=1/4: x1=(0,4/5), r1=(-2/5,1/5). Restarting gives
        # x2=(-32/65,68/65), r2=(-2/65,-3/65), whereas GMRES(2) solves exactly.
        restarted_second=[-coupling/(denominator*second_denominator),
                          (1+coupling*coupling/second_denominator)/denominator]
        restarted_residual=coupling**4/(denominator*math.sqrt(second_denominator))
        for jacobi in [0,1]:
            diagonal=8 if jacobi else 1
            matrix=dense_csr([[1,coupling*diagonal],[0,diagonal]])
            first=[0,1/(denominator*diagonal)]
            solution=[-coupling,1/diagonal]
            for restart in [1,2]:
                final=([restarted_second[0],restarted_second[1]/diagonal]
                       if restart==1 else solution)
                final_residual=restarted_residual if restart==1 else 0
                add('shifted Jordan s=%g restart %d Jacobi %d'%(strength,restart,jacobi),
                    matrix,[0,1],expected=final,reason='iteration_limit' if restart==1 else 'converged',
                    restart=restart,jacobi=jacobi,limit=2,
                    analytic_steps=dict(iterates=[[0,0],first,final],residuals=[1,first_residual,final_residual]))
    return cases


def unpack(actual, n, capture):
    return unpack_solver(actual, n, capture, gmres=True)


def check_result(actual, case):
    n, options = case['a']['rows'], case['options']
    r = unpack(actual, n, options['capture'])
    check_solver(r, case)
    iterations = r['iterations']
    ensure(r['residuals'][0] == r['estimated_residuals'][0], 'incorrect initial estimate')
    m = min(options['restart'], n, options['limit'])
    expected_starts = list(range(m, iterations, m)) if m else []
    # A cycle may fail before accepting its first update. That start is retained.
    failed_start = (r['reason'] in (2, 3) and m > 0 and iterations > 0 and iterations % m == 0
                    and r['restarts'] == expected_starts + [iterations])
    ensure(r['restarts'] == expected_starts or failed_start, 'incorrect restart indices')
    if case.get('name') == 'GMRES nonsymmetric analytic':
        expected = [635/425, 508/425]
        ensure(iterations >= 1 and all(abs(x-y) < 1e-12 for x, y in zip(r['iterates'][1], expected)),
               'incorrect first GMRES iterate')
        ensure(abs(r['estimated_residuals'][1] - true_residual(case, expected)) < 1e-12,
               'incorrect first GMRES estimate')
    if case.get('analytic_steps') is not None:
        expected = case['analytic_steps']
        ensure(iterations + 1 == len(expected['residuals']), 'incorrect analytic iteration count')
        # These unit-RHS 2x2 cases are well scaled. An absolute floor allows
        # rounding in zero components and cancellation at the exact solution.
        for frame, reference in zip(r['iterates'], expected['iterates']):
            ensure(norm([x-y for x, y in zip(frame, reference)]) <= 2e-12 * max(1, norm(reference)),
                   'incorrect analytic iterate')
        for history in [r['residuals'], r['estimated_residuals']]:
            ensure(all(abs(value-reference) <= 2e-12 for value, reference in zip(history, expected['residuals'])),
                   'incorrect analytic residual history')
    return r
