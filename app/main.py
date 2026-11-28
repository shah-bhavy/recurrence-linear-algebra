from flask import Flask, request, render_template_string, send_file
from math_engine.core import companion, characteristic, matrix_term, spectral
from db.store import connect, recurrence, save_term
from benchmark import run, plot
import io, base64, math
from xml.sax.saxutils import escape
app=Flask(__name__)

STYLE='''<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><style>
*{box-sizing:border-box}body{font:16px system-ui;background:#eef3f8;color:#14243b;max-width:1100px;margin:30px auto;padding:16px}section{background:white;padding:24px;border-radius:12px;margin:15px 0;box-shadow:0 2px 10px #14243b0a}input,select,button{padding:10px;margin:6px;border:1px solid #aab9cb;border-radius:6px}button,.nav{background:#086b79;color:white;padding:10px 16px;border:0;border-radius:6px;text-decoration:none;display:inline-block;cursor:pointer}a{color:#086b79}pre{white-space:pre-wrap;overflow-wrap:anywhere}img{max-width:100%}math{font-size:1.25em}math[display=block]{margin:16px 0}h2{font-size:1.3rem}h3{font-size:1.04rem}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:14px}.tile{background:#f5f8fb;border:1px solid #dce5ed;border-radius:8px;padding:12px;overflow-x:auto}.scroll{overflow-x:auto}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}th,td{text-align:left;padding:10px;border-bottom:1px solid #dce5ed;vertical-align:top}th{background:#e9f0f5}td{overflow-wrap:anywhere}small,.muted{color:#526478}.error{color:#a12626}nav{display:flex;gap:10px;flex-wrap:wrap}.result{font-size:1.15rem;overflow-wrap:anywhere}code{white-space:normal} .pager{display:flex;gap:15px;align-items:center;margin-top:15px}
</style>'''
NAV='''<nav><a class="nav" href="/">Solver</a><a class="nav" href="/admin">Database admin panel</a></nav>'''

def tag(t, x): return '<'+t+'>'+str(x)+'</'+t+'>'
def mi(x): return tag('mi',escape(str(x)))
def mn(x): return tag('mn',escape(str(x)))
def mo(x): return tag('mo',escape(str(x)))
def group(*x): return tag('mrow',''.join(x))
def sup(x,y): return tag('msup',x+y)
def sub(x,y): return tag('msub',x+y)
def frac(x,y): return tag('mfrac',x+y)
def root(x): return tag('msqrt',x)
def par(x): return group(mo('('),x,mo(')'))
def mathml(x): return '<math xmlns="http://www.w3.org/1998/Math/MathML" display="block">'+x+'</math>'
def num(x):
    z=complex(x); re=0 if abs(z.real)<1e-10 else z.real; im=0 if abs(z.imag)<1e-10 else z.imag
    def real(v): return group(mo('−'),mn(f'{abs(v):.8g}')) if v<0 else mn(f'{v:.8g}')
    if not im: return real(re)
    return group(real(re),mo('+' if im>0 else '−'),mn(f'{abs(im):.8g}'),mi('i')) if re else group(real(im),mi('i'))
def matrix(a):
    return group('<mo stretchy="true" fence="true">[</mo>',tag('mtable',''.join(tag('mtr',''.join(tag('mtd',x if isinstance(x,str) else num(x)) for x in row)) for row in a)),'<mo stretchy="true" fence="true">]</mo>')
def eq(a,b): return group(a,mo('='),b)
def polynomial(c):
    k=len(c); parts=[]
    for i,v in enumerate(characteristic(c)):
        if not v: continue
        p=k-i
        if parts or v<0: parts.append(mo('+' if v>0 else '−'))
        if abs(v)!=1 or p==0: parts.append(mn(abs(v)))
        if p: parts.append(sup(mi('λ'),mn(p)) if p>1 else mi('λ'))
    return mathml(eq(group(*parts),mn(0)))
def preview(txt, limit=240):
    return txt if len(txt)<=limit else txt[:limit//2]+' … '+txt[-limit//2:]+f' ({len(txt.lstrip("-")):,} digits)'
def math_results(c,s,n):
    roots,p,d,pi,w=spectral(c,s); k=len(c); fib=c==[1,1] and s==[0,1]
    tiles=[('Companion matrix',mathml(eq(mi('A'),matrix(companion(c))))),('Initial state (newest first)',mathml(eq(mi('V'),matrix([[x] for x in s[::-1]])))),('Characteristic equation',polynomial(c))]
    if n>=k-1:
        tiles.append(('Matrix power used for this term',mathml(eq(sub(mi('a'),mn(n)),sub(par(group(sup(mi('A'),mn(n-k+1)),mi('V'))),mn(1))))))
    for j,r in enumerate(roots,1):
        val=num(r)
        if fib: val=frac(group(mn(1),mo('+' if j==1 else '−'),root(mn(5))),mn(2))
        tiles.append((f'Eigenvalue {j}',mathml(eq(sub(mi('λ'),mn(j)),val))))
        tiles.append((f'Eigenvector {j} (numerical)',mathml(eq(sub(mi('X'),mn(j)),matrix([[row[j-1]] for row in p])))))
    if fib:
        a=frac(group(mn(1),mo('+'),root(mn(5))),mn(2)); b=frac(group(mn(1),mo('−'),root(mn(5))),mn(2))
        p=[[a,b],[1,1]]; d=[[a,0],[0,b]]
    tiles.extend([('P — eigenvector columns',mathml(eq(mi('P'),matrix(p)))),('D — eigenvalue diagonal',mathml(eq(mi('D'),matrix(d))))])
    if pi is not None:
        inv=group(frac(mn(1),root(mn(5))),matrix([[1,group(mo('−'),par(b))],[-1,a]])) if fib else matrix(pi)
        tiles.append(('Inverse of P',mathml(eq(sup(mi('P'),group(mo('−'),mn(1))),inv))))
    pinv=sup(mi('P'),group(mo('−'),mn(1)))
    identity=mathml(eq(mi('D'),group(pinv,mi('A'),mi('P'))))+mathml(eq(sup(mi('A'),mi('n')),group(mi('P'),sup(mi('D'),mi('n')),pinv))) if pi is not None else ''
    formula=''
    if fib:
        a=frac(group(mn(1),mo('+'),root(mn(5))),mn(2)); b=frac(group(mn(1),mo('−'),root(mn(5))),mn(2))
        formula=mathml(eq(sub(mi('F'),mi('n')),frac(group(sup(par(a),mi('n')),mo('−'),sup(par(b),mi('n'))),root(mn(5)))))
    elif w is not None:
        terms=[]
        for j,(x,y) in enumerate(zip(w,roots)):
            if j: terms.append(mo('+'))
            terms.extend([par(num(x)),mo('×'),sup(par(num(y)),mi('n'))])
        formula=mathml(group(sub(mi('a'),mi('n')),mo('≈'),group(*terms)))
    return tiles,identity,formula,max(map(abs,roots))

TABLE='''{% macro table(headers, rows) %}<div class="scroll"><table><thead><tr>{% for h in headers %}<th>{{h}}</th>{% endfor %}</tr></thead><tbody>{% for row in rows %}<tr>{% for cell in row %}<td>{{cell}}</td>{% endfor %}</tr>{% else %}<tr><td colspan="{{headers|length}}">No saved records.</td></tr>{% endfor %}</tbody></table></div>{% endmacro %}'''
PAGE='''<!doctype html><title>Group 13 | Recurrence Lab</title>'''+STYLE+TABLE+'''<h1>Linear Recurrence Lab</h1><p>JG University · Group 13</p>'''+NAV+'''<section><form method="post"><label>Preset <select name="preset" id="preset" onchange="const p=this.value;if(p==='Fibonacci'){document.getElementById('c').value='1,1';document.getElementById('s').value='0,1'}if(p==='Tribonacci'){document.getElementById('c').value='1,1,1';document.getElementById('s').value='0,0,1'}">{% for p in ['Custom','Fibonacci','Tribonacci'] %}<option {% if p==preset %}selected{% endif %}>{{p}}</option>{% endfor %}</select></label><br><label>Coefficients <input id="c" name="c" value="{{c}}" oninput="document.getElementById('preset').value='Custom'"></label><label>Initial terms <input id="s" name="s" value="{{s}}" oninput="document.getElementById('preset').value='Custom'"></label><label>n <input type="number" name="n" min="0" max="1000000" value="{{n}}"></label><br><button name="action" value="solve">Solve</button><button name="action" value="bench">Benchmark to 1,000,000 (may take minutes)</button></form></section>
{% if error %}<section class="error">{{error}}</section>{% endif %}
{% if result is defined %}<section><h2>Exact term (n = {{n}})</h2><div class="result">{{result}}</div><p><a href="/term/{{rid}}/{{n}}">Download full exact value</a></p><h2>Notebook-style mathematics</h2><div class="grid">{% for title,expr in tiles %}<div class="tile"><h3>{{title}}</h3>{{expr|safe}}</div>{% endfor %}</div><h2>Diagonalisation</h2>{% if identity %}{{identity|safe}}<p>Raising a diagonal matrix to a power raises each diagonal element to that power.</p>{% else %}<p>Ordinary diagonalisation unavailable: repeated or numerically indistinguishable eigenvalues. Exact matrix exponentiation still works.</p>{% endif %}<h2>Closed form</h2>{% if formula %}{{formula|safe}}<p>A formula in n alone, derived from the eigenvalues and initial terms. {% if preset!='Fibonacci' %}Numerical coefficients and roots are rounded for display.{% endif %} Exact large terms use integer matrix exponentiation instead.</p>{% else %}<p>A simple distinct-root formula is unavailable for this recurrence.</p>{% endif %}<p>Dominant eigenvalue magnitude: <strong>{{'%.8g'|format(rho)}}</strong>. Actual growth also depends on initial terms and repeated roots.</p></section>{% endif %}
{% if graph %}<section><h2>New measured runtimes</h2><img src="data:image/png;base64,{{graph}}" alt="Measured runtimes">{{table(['n','Method','Seconds'],rows)}}</section>{% endif %}
<section><h2>Stored computed terms</h2>{{table(['Recurrence ID','n','Characters in exact result'],history)}}<h2>Stored benchmarks (latest 30)</h2>{{table(['Recurrence ID','n','Method','Seconds'],benchmarks)}}<p class="muted">These are saved database records, not a new benchmark. DP uses a full table through n = 10,000 and rolling storage thereafter.</p><a href="/admin?table=benchmarks">View all benchmark records</a></section>'''

@app.route('/',methods=['GET','POST'])
def home():
    ctx=dict(c='1,1',s='0,1',n=10,preset='Fibonacci'); db=connect()
    try:
        if request.method=='POST':
            preset=request.form['preset']; n=int(request.form['n']); ctx.update(c=request.form['c'],s=request.form['s'],n=n,preset=preset)
            if preset=='Fibonacci': c,s=[1,1],[0,1]
            elif preset=='Tribonacci': c,s=[1,1,1],[0,0,1]
            else: c=[int(x) for x in request.form['c'].split(',')]; s=[int(x) for x in request.form['s'].split(',')]
            if not 1<=len(c)<=3 or len(c)!=len(s) or not 0<=n<=1000000 or any(abs(x)>100 for x in c+s): raise ValueError('Use order 1–3, matching initial terms, integers within ±100 and n=0–1,000,000.')
            ctx.update(c=','.join(map(str,c)),s=','.join(map(str,s)))
            r=recurrence(db,c,s); v=matrix_term(c,s,n); save_term(db,r,n,v)
            tiles,identity,formula,rho=math_results(c,s,n)
            ctx.update(result=preview(str(v)),rid=r,tiles=tiles,identity=identity,formula=formula,rho=rho)
            if request.form['action']=='bench':
                rows=run(c,s,[100,1000,10000,100000,1000000]); fig=plot(rows); buf=io.BytesIO(); fig.savefig(buf,format='png'); import matplotlib.pyplot as plt; plt.close(fig)
                ctx.update(graph=base64.b64encode(buf.getvalue()).decode(),rows=[(i,m,f'{t:.6f}') for i,m,t in rows])
    except Exception as e: ctx['error']=str(e)
    finally:
        ctx['history']=db.execute('SELECT recurrence_id,n,length(value) FROM computed_terms ORDER BY id DESC LIMIT 10').fetchall()
        ctx['benchmarks']=[(r,n,m,f'{t:.6f}') for r,n,m,t in db.execute('SELECT recurrence_id,n,method,seconds FROM benchmarks ORDER BY id DESC LIMIT 30')]; db.close()
    return render_template_string(PAGE,**ctx)

ADMIN='''<!doctype html><title>Database admin | Group 13</title>'''+STYLE+TABLE+'''<h1>Database admin panel</h1><p>SQLite · db/results.sqlite3 · Read-only viewer</p>'''+NAV+'''<section><div class="grid">{% for name,count in counts.items() %}<div class="tile"><a href="/admin?table={{name}}"><strong>{{name}}</strong></a><p>{{count}} records</p></div>{% endfor %}</div></section><section><h2>{{selected}}</h2><p>SQL: <code>SELECT * FROM {{selected}} ORDER BY id DESC</code> (paginated)</p><div class="scroll"><table><thead><tr>{% for h in headers %}<th>{{h}}</th>{% endfor %}{% if selected=='computed_terms' %}<th>Exact value</th>{% endif %}</tr></thead><tbody>{% for row in rows %}<tr>{% for cell in row %}<td>{{cell}}</td>{% endfor %}{% if selected=='computed_terms' %}<td><a href="/term/{{row[1]}}/{{row[2]}}">Download</a></td>{% endif %}</tr>{% else %}<tr><td colspan="{{headers|length}}">No records.</td></tr>{% endfor %}</tbody></table></div><div class="pager">{% if page>1 %}<a href="/admin?table={{selected}}&page={{page-1}}">Previous</a>{% endif %}<span>Page {{page}} of {{pages}}</span>{% if page<pages %}<a href="/admin?table={{selected}}&page={{page+1}}">Next</a>{% endif %}</div></section><section><h2>Table schema</h2><pre>{{schema}}</pre><p class="muted">recurrence_id references recurrences.id. Large integer values are stored as TEXT to preserve every digit.</p></section>'''
@app.route('/admin')
def admin():
    tables=('recurrences','computed_terms','benchmarks'); selected=request.args.get('table','recurrences')
    if selected not in tables: return 'Unknown table',400
    db=connect()
    try:
        counts={t:db.execute('SELECT count(*) FROM '+t).fetchone()[0] for t in tables}; pages=max(1,math.ceil(counts[selected]/25)); page=min(pages,max(1,request.args.get('page',1,type=int)))
        cur=db.execute('SELECT * FROM '+selected+' ORDER BY id DESC LIMIT 25 OFFSET ?',((page-1)*25,)); headers=[x[0] for x in cur.description]; rows=cur.fetchall()
        if selected=='computed_terms': rows=[(i,r,n,preview(v,100)) for i,r,n,v in rows]
        if selected=='benchmarks': rows=[(i,r,n,m,f'{t:.6f}') for i,r,n,m,t in rows]
        schema=db.execute('SELECT sql FROM sqlite_master WHERE type=? AND name=?',('table',selected)).fetchone()[0]
        return render_template_string(ADMIN,counts=counts,selected=selected,headers=headers,rows=rows,page=page,pages=pages,schema=schema)
    finally: db.close()
@app.route('/term/<int:r>/<int:n>')
def term(r,n):
    db=connect(); row=db.execute('SELECT value FROM computed_terms WHERE recurrence_id=? AND n=?',(r,n)).fetchone(); db.close()
    return send_file(io.BytesIO(row[0].encode()),mimetype='text/plain',as_attachment=True,download_name=f'term_{n}.txt') if row else ('Not found',404)
if __name__=='__main__': app.run(debug=False)
