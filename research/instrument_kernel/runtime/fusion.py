"""Derive grouped, fault-tolerant instruments from certified operators."""
import sympy as s
from . import descriptor, projector, linear


def _check(ok, msg):
    if not ok:
        raise ValueError(msg)


def _source(request, proof=None):
    kind = request['source']
    src = request['model']
    if kind == 'descriptor':
        mod = descriptor
    elif kind == 'projector':
        mod = projector
    else:
        raise ValueError('unsupported source')
    if proof is None:
        proof = mod.build(src)
    mod.verify(src, proof)
    if kind == 'descriptor':
        _check('state' not in request and type(request.get('derivative',0)) is int,
               'descriptor supplies its own state')
        d = request.get('derivative',0)
        _check(0<=d<len(proof['state_derivatives']), 'unavailable derivative')
        n = proof['dimension']
        T = linear.matrix(proof['finite_projector'],n)
        x = linear.matrix([proof['state_derivatives'][d]],n).T
    else:
        _check('derivative' not in request and 'state' in request,'supply quotient coordinates')
        _check(proof['status']=='certified','spectral ownership was not certified')
        n = len(src['P'])-1
        x = linear.matrix([request['state']],n).T
        # Companion multiplication by x in ascending monomial order. Horner
        # evaluation gives multiplication by the certified quotient idempotent.
        C = s.zeros(n)
        for j in range(n-1):
            C[j+1,j]=1
        C[:,n-1] = s.Matrix([-linear.scalar(c) for c in src['P'][:0:-1]])
        T = s.zeros(n)
        for c in proof['projector']:
            T = T*C+linear.scalar(c)*s.eye(n)
    _check(T*T==T and T.rank()>0,'nonzero idempotent required')
    return proof,T,x


def _derive(request,T,x):
    E = request.get('errors',0)
    H = request.get('erasures',0)
    _check(all(type(k) is int and k>=0 for k in (E,H)), 'invalid fault budget')
    rank = T.rank()
    n = rank+2*E+H
    _check(n<=11,'at most eleven required channels')
    # Select independent target coordinates. Each new scalar instrument is a
    # distinct evaluation of the polynomial whose coefficients are those rows.
    idx = list(T.T.rref()[1])
    B = T[idx,:]
    candidates = []
    for t in range(n+1):
        row = s.Matrix([[t**j for j in range(rank)]])*B
        candidates.append({'id':f'e{t:02}', 'cost':t+1,'rows':linear.rows(row)})
    return dict(target=linear.rows(T),errors=E,erasures=H,sensors=candidates)


def _readings(request,problem,design,x):
    sys=linear.Problem(problem)
    chosen = design['chosen']
    y = {i:linear.vector(sys.ops[i]*x) for i in chosen}
    for i in request.get('drop',[]):
        _check(type(i) is str and i in y,'invalid erasure')
        del y[i]
    faults=request.get('replace',{})
    _check(type(faults) is dict and faults.keys()<=y.keys(),'unknown corrupt channel')
    _check(len(faults)<=sys.e,'too many declared corruptions')
    for i,v in faults.items():
        y[i] = linear.vector(linear.matrix([v],1).T)
    return y


def _validate(request):
    _check(type(request) is dict and {'source','model'}<=request.keys()<=
           {'source','model','state','derivative','errors','erasures','drop','replace'},
           'unexpected fusion request fields')
    _check(type(request.get('drop',[])) is list,'expected erasure list')


def build(request):
    _validate(request)
    proof,T,x = _source(request)
    problem = _derive(request,T,x)
    design=linear.build(problem)
    _check(design['status']=='optimal','no certified candidate set')
    readings=_readings(request,problem,design,x)
    decoded=linear.decode(problem,design,readings)
    return dict(source_proof=proof,linear_request=problem,linear_proof=design,
                readings=readings,decoded=decoded,truth=linear.vector(T*x))


def verify(request,result):
    _validate(request)
    _check(type(result) is dict and set(result)==
           {'source_proof','linear_request','linear_proof','readings','decoded','truth'},
           'bad result structure')
    _check(type(result['source_proof']) is dict,'missing source proof')
    _,T,x = _source(request,result['source_proof'])
    problem = _derive(request,T,x)
    _check(result['linear_request']==problem,'source link mismatch')
    design=result['linear_proof']
    linear.verify(problem,design)
    _check(design['status']=='optimal','no certified design')
    readings=_readings(request,problem,design,x)
    _check(readings==result['readings'],'readings changed')
    decoded=linear.decode(problem,design,readings)
    _check(decoded==result['decoded'] and decoded['target']==result['truth']==linear.vector(T*x),
           'wrong recovered mode')


def examples():
    common=dict(errors=1,erasures=1,drop=['e00'],replace={'e02':['17']})
    return {
        'fusion-descriptor':dict(common,source='descriptor',model=descriptor.examples()['descriptor-mixed'],derivative=2),
        'fusion-spectral':dict(common,source='projector',model=projector.examples()['projector-interlaced'],state=[1,2,3,4]),
    }
