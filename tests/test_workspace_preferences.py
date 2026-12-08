"""Real Chromium layout and popup lifecycle; mock compute worker/cameras/storage."""
from pathlib import Path
import os,re,json
from playwright.sync_api import sync_playwright
ROOT=Path(__file__).resolve().parents[1]
KEY='vascumorph.v093.workspace.preferences.v1'
with sync_playwright() as p:
 b=p.chromium.launch(executable_path=os.environ.get('CHROMIUM','/usr/bin/chromium' if Path('/usr/bin/chromium').is_file() else p.chromium.executable_path),headless=True,args=['--no-sandbox'])
 ctx=b.new_context(viewport={'width':1600,'height':1000}); errors=[]
 def boot(stored=None,blocked=False):
  page=ctx.new_page();page.set_default_timeout(6000);page.on('pageerror',lambda e:errors.append(str(e)))
  page.set_content(re.sub(r'<script[^>]*></script>|<link[^>]*>','',(ROOT/'static/index.html').read_text()))
  page.add_style_tag(content=(ROOT/'static/style.css').read_text())
  page.evaluate('''([key,data,blocked])=>{window.store=data===null?{}:{[key]:JSON.stringify(data)};Object.defineProperty(window,'localStorage',{configurable:true,get(){if(blocked)throw Error('storage disabled');return {getItem:k=>store[k]??null,setItem:(k,v)=>store[k]=v}}});window.workerCount=0;window.Worker=class{constructor(){workerCount++}postMessage(m){queueMicrotask(()=>this.onmessage({data:{id:m.id,result:true}}))}terminate(){}}}''',[KEY,stored,blocked])
  for f in ['client.js','app.js']:page.add_script_tag(content=(ROOT/'static'/f).read_text())
  page.evaluate('''()=>{overview={canvas:$('overview'),draw(c){this.cam={...c,aspect:1}}};scope={canvas:$('scope'),draw(c){this.cam=c?{...c,aspect:1}:null}}}''')
  page.wait_for_function('runtimeReady');return page
 page=boot();page.select_option('#theme','violet');page.select_option('#method','highhu');page.fill('#guard','1.4');page.fill('#res','0.5');page.fill('#opening','2');page.fill('#smooth','0.35');page.fill('#iterations','6');page.check('#smoothVascular');page.select_option('#meshFormat','ply')
 saved=page.evaluate('JSON.parse(store[preferenceKey])');assert saved==dict(theme='violet',method='highhu',meshFormat='ply',smoothVascular=True,guard=1.4,low=180,high=550,res=.5,opening=2,smooth=.35,iterations=6),saved
 page.close();page=boot(saved);assert page.locator('#theme').input_value()=='violet';assert page.locator('html').get_attribute('data-theme')=='violet';assert page.locator('#res').input_value()=='0.5';assert page.locator('#smoothVascular').is_checked();assert page.locator('#meshFormat').input_value()=='ply';assert page.evaluate('!meta && seed===null && aorticLandmarks.length===0')
 page.select_option('#method','whole');assert page.locator('#res').input_value()=='0' and not page.locator('#smoothVascular').is_checked();assert page.evaluate("JSON.parse(store[preferenceKey]).method==='whole'");page.select_option('#method','highhu')
 print('PASS persistent reconstruction settings, theme, mode normalization; no patient state saved',flush=True)
 # Scroll slowly at the workspace edge, keeping panel growth in content coordinates.
 g=page.locator('.height-grip').first;g.scroll_into_view_if_needed();box=g.bounding_box();article=page.locator('article').bounding_box();x=box['x']+box['width']/2;y=box['y']+5
 initial=page.evaluate("[document.querySelector('article').scrollTop,$('overviewPort').clientHeight,document.querySelector('article').scrollHeight]")
 page.mouse.move(x,y);page.mouse.down();page.mouse.move(x,article['y']+article['height']-7,steps=6);page.wait_for_timeout(600)
 later=page.evaluate("[document.querySelector('article').scrollTop,$('overviewPort').clientHeight,document.querySelector('article').scrollHeight]")
 page.mouse.up();assert 8<later[0]-initial[0]<240,(initial,later);assert later[1]>initial[1] and later[2]>initial[2],(initial,later)
 after=page.evaluate("document.querySelector('article').scrollTop");page.wait_for_timeout(150);assert abs(page.evaluate("document.querySelector('article').scrollTop")-after)<3
 print('PASS gradual edge scrolling and live scroll extent',initial,later,flush=True)
 page.click('#resetLayout');page.evaluate("document.querySelector('article').scrollTop=0")
 # Actual independent browser windows, one session, original DOM nodes.
 ids=['overviewPort','scopePort','axialWrap','sectionContent'];wins=[]
 for i,id in enumerate(ids):
  page.bring_to_front();head=page.locator('#'+id).locator('..').locator('.panelhead')
  with page.expect_popup(timeout=7000) as event:
   if i==0:
    h=head.locator('b');h.scroll_into_view_if_needed();r=h.bounding_box();page.mouse.move(r['x']+5,r['y']+5);page.mouse.down();page.mouse.move(r['x']+65,r['y']+40,steps=4);page.mouse.up()
   else:head.locator('.detach-view').click()
  win=event.value;wins.append(win);win.on('pageerror',lambda e:errors.append(str(e)));win.wait_for_selector('#'+id);assert win.locator('html').get_attribute('data-theme')=='violet';assert page.evaluate(f"$('{id}').ownerDocument!==document")
 assert page.evaluate('floatingViews.size===4 && workerCount===1')
 assert wins[1].locator('#travel').count()==1
 page.select_option('#theme','mint');assert all(w.locator('html').get_attribute('data-theme')=='mint' for w in wins)
 # Existing controls still execute in detached document.
 wins[2].click('#huProbeToggle');assert page.evaluate('huProbeEnabled===true');wins[2].click('#huProbeToggle');assert page.evaluate('huProbeEnabled===false')
 wins[0].locator('.detach-view').click();page.wait_for_function('floatingViews.size===3');assert page.locator('#overviewPort').count()==1
 for win in wins[1:]:win.close()
 page.wait_for_function('floatingViews.size===0');assert all(page.locator('#'+id).count()==1 for id in ids);assert page.locator('article > .controls #travel').count()==1
 print('PASS four simultaneous real popups, title drag, theme sync, original controls, close/redock',flush=True)
 page.close();page=boot({'theme':'nonexistent','method':'unknown','guard':99,'low':999,'high':100,'opening':1.5,'smoothVascular':'true'});assert page.locator('#theme').input_value()=='slate';assert page.locator('#method').input_value()=='whole';assert page.locator('#guard').input_value()=='0.8';assert page.locator('#low').input_value()=='180';page.close()
 page=boot(blocked=True);page.select_option('#theme','forest');assert page.locator('html').get_attribute('data-theme')=='forest';page.close();assert not errors,errors;print('PASS corrupt and blocked preference storage',flush=True);b.close()
