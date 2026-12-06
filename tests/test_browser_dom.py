"""Chromium DOM/interaction test without network navigation. WebGL calls are
not tested here; mock cameras allow testing 2D overlay projections. The live
HTTP backend and shader compilation are covered separately."""
from pathlib import Path
import re, os
from playwright.sync_api import sync_playwright
ROOT=Path(__file__).resolve().parents[1]
with sync_playwright() as p:
    b=p.chromium.launch(executable_path=os.environ.get('CHROMIUM', '/usr/bin/chromium' if Path('/usr/bin/chromium').is_file() else p.chromium.executable_path),headless=True,args=['--no-sandbox','--use-angle=swiftshader','--enable-unsafe-swiftshader'])
    page=b.new_page(viewport={'width':1600,'height':1000});page.set_default_timeout(6000); errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
    html=ROOT.joinpath('static/index.html').read_text();html=re.sub(r'<script[^>]*></script>|<link[^>]*>','',html)
    page.set_content(html);page.add_style_tag(content=ROOT.joinpath('static/style.css').read_text())
    # Fake Worker replies through real BrowserEngineClient; no network permitted.
    page.evaluate("""()=>{window.netCalls=0;window.fetch=()=>{netCalls++;throw Error('Unexpected fetch')};window.Worker=class {postMessage(m){let result=true,d=m.data||{};if(m.op==='slice-raw'){let n=10000,b=new ArrayBuffer(n*3);new Int16Array(b,0,n).fill(200);result=b}if(m.op==='navigate')result={position:d.target,blocked:false};if(m.op==='section')result={area:314,equivalent:20,max:21,min:19,clipped:false,contour:[[0,0,50],[5,0,50],[5,5,50],[0,0,50]],image:'data:image/png;base64,iVBORw0KGgo='};queueMicrotask(()=>this.onmessage({data:{id:m.id,result}}))}terminate(){}}}""")
    page.add_script_tag(content=ROOT.joinpath('static/client.js').read_text())
    page.add_script_tag(content=ROOT.joinpath('static/app.js').read_text())
    page.evaluate("""()=>{mesh={bounds:[[-20,-20,0],[20,20,100]]};meta={spacing:[1,1,1],shape:[100,100,100]};path=[[0,0,40],[0,0,50],[0,0,60]];lengths=[0,10,20];index=1;overview={canvas:$('overview'),draw(c){this.cam={...c,aspect:this.canvas.clientWidth/this.canvas.clientHeight}}};scope={canvas:$('scope'),draw(c){this.cam=c?{...c,aspect:this.canvas.clientWidth/this.canvas.clientHeight}:null}};fit();updateTravel()}""")
    assert page.locator('#showBranchOpenings').is_checked()
    page.check('#aortaOnly');assert page.locator('#smoothVascular').is_disabled() and page.locator('#res').is_disabled()
    assert page.locator('#res').input_value()=='0'
    page.uncheck('#aortaOnly');assert not page.locator('#smoothVascular').is_disabled()
    page.check('#aorticGuided');assert page.locator('#smoothVascular').is_disabled();page.uncheck('#aorticGuided')
    print('PASS guided reconstruction UI controls (mock worker)')
    assert page.evaluate("""()=>{mesh.openings=[{center:[0,0,60],normal:[0,0,1],radius:2,length_mm:8},{center:[0,0,20],normal:[0,0,1],radius:2,length_mm:8}];let a=[];View.prototype.branchMarks.call({gl:{LINES:1},lines:(pts,col,type)=>a.push({pts,col,type})},scopeCam());return a.length===1&&a[0].pts.length===68&&a[0].pts.every(p=>p[2]===60)}""")
    page.uncheck('#showBranchOpenings');assert not page.locator('#showBranchOpenings').is_checked();page.check('#showBranchOpenings')
    print('PASS branch marker ring, forward visibility filter, checkbox (mock GL draw)')
    page.select_option('#theme','violet'); assert page.locator('html').get_attribute('data-theme')=='violet'
    grip=page.locator('.height-grip').first;grip.scroll_into_view_if_needed();b0=grip.bounding_box();page.mouse.move(b0['x']+b0['width']/2,b0['y']+5);page.mouse.down();page.mouse.move(b0['x']+b0['width']/2,b0['y']+85,steps=5);page.mouse.up();assert abs(page.locator('#overviewPort').bounding_box()['height']-480)<2
    for id in ['scopePort','axialWrap','sectionContent']:
        h=page.locator('#'+id).bounding_box()['height'];g=page.locator('.height-grip[data-target='+id+']');g.focus();g.press('ArrowDown');assert abs(page.locator('#'+id).bounding_box()['height']-h-20)<2
    split=page.locator('.splitter').first; split.focus();split.press('ArrowLeft');assert '47%' in page.locator('#topRow').get_attribute('style')
    page.evaluate('zoomAxial(2)');assert page.locator('#axial').bounding_box()['width']>page.locator('#axialWrap').bounding_box()['height']
    # Pixel geometry tests against actual Chromium layout, not mocked rectangles.
    page.evaluate("()=>{let im=document.createElement('canvas');im.width=100;im.height=100;axialImage=im;axialLoadedZ=0;$('slice').value=0;paintAxial();imageZoom()}")
    assert page.evaluate("()=>{let c=$('axial').getBoundingClientRect(),w=$('axialWrap').getBoundingClientRect();return Math.abs(c.x+c.width/2-w.x-w.width/2)<1 && Math.abs(c.y+c.height/2-w.y-w.height/2)<1}")
    page.evaluate("()=>{let r=$('axialWrap').getBoundingClientRect(),e={clientX:r.x+r.width/2+20,clientY:r.y+r.height/2+30},before=axialPoint(e);zoomAxial(3,e);window.zoomError=Math.hypot(...sub(axialPoint(e),before))}")
    assert page.evaluate('zoomError<.002'),page.evaluate('zoomError')
    page.click('#seedMode');page.evaluate("()=>{let r=$('axialWrap').getBoundingClientRect();$('axial').dispatchEvent(new MouseEvent('click',{clientX:r.x+r.width/2,clientY:r.y+r.height/2}));window.expectedSeed=[0,Math.floor(axialCenter[1]*100),Math.floor(axialCenter[0]*100)]}")
    assert page.evaluate('seed!==null && Math.abs(seed[1]-expectedSeed[1])<=1 && Math.abs(seed[2]-expectedSeed[2])<=1')
    page.click('#clearSeed');assert page.evaluate("seed===null && mode==='inspect' && $('segment').disabled && mesh!==null")
    page.evaluate("()=>{let r=$('axialWrap').getBoundingClientRect();$('axial').dispatchEvent(new MouseEvent('click',{clientX:r.x+r.width/2,clientY:r.y+r.height/2}))}");assert page.evaluate('seed===null')
    page.click('#axialFit');assert page.evaluate('axialCenter.every(v=>v===.5)')
    # Physical scale widths: DICOM anisotropic spacing, resize, zoom, and focal-plane projection.
    page.evaluate("()=>{meta.spacing=[1.25,.8,.645];imageZoom();render()}")
    page.wait_for_function("!$('axialScaleBar').hidden && !$('overviewScale').hidden")
    def check_scales():
        assert page.evaluate("""()=>{let a=$('axialScaleBar'),o=$('overviewScale'),c=$('axial'),v=$('overview'),read=e=>[parseFloat(e.querySelector('.metric-value').textContent),parseFloat(e.querySelector('.metric-line').style.width)];let [am,ap]=read(a),[om,op]=read(o),cam=overview.cam,depth=dot(sub(state.center,cam.eye),cam.forward),expected=om*v.clientHeight/(2*depth*Math.tan(cam.fov*deg/2));return !a.hidden&&!o.hidden&&Math.abs(ap-am*c.getBoundingClientRect().width/(meta.shape[2]*meta.spacing[2]))<.05&&Math.abs(op-expected)<.05&&a.textContent.trim().endsWith('mm')&&o.textContent.trim().endsWith('mm')}""")
    check_scales()
    page.evaluate("zoomAxial(2);$('overviewIn').click()")
    page.wait_for_timeout(100);check_scales()
    page.evaluate("$('overviewPort').style.height='520px';$('axialWrap').style.height='380px'")
    page.wait_for_timeout(100);check_scales()
    page.evaluate("$('overviewPort').style.removeProperty('height');$('axialWrap').style.removeProperty('height');meta.spacing=[1,1,1];$('axialFit').click();fit()")
    page.wait_for_timeout(100)
    print('PASS metric scales: calibrated anisotropic spacing, zoom, and resizing')

    page.evaluate("()=>{ $('slice').max=$('sliceNum').max=99;refreshSlice(40)}");page.wait_for_function('axialLoadedZ===40');page.wait_for_function('sliceCache.size>=5');page.evaluate('refreshSlice(41)');page.wait_for_function('axialLoadedZ===41');assert page.evaluate('rawCurrent.hu[0]===200')
    page.locator('#axialWrap').scroll_into_view_if_needed();r=page.locator('#axialWrap').bounding_box();x=r['x']+r['width']/2;y=r['y']+r['height']/2
    page.mouse.move(x,y);page.locator('#axialWrap').focus();page.keyboard.down('z');page.mouse.down();page.mouse.move(x,y-65,steps=6);page.mouse.up();page.keyboard.up('z');assert page.evaluate('axialScale>1.8 && seed===null')
    page.mouse.move(x,y);page.keyboard.down('w');page.mouse.down();page.mouse.move(x+40,y-25,steps=6);page.mouse.up();page.keyboard.up('w');page.wait_for_function('windowWidth===680 && windowLevel===250');assert page.evaluate('seed===null')
    assert page.evaluate("()=>{let p=$('axial').getContext('2d').getImageData(0,0,1,1).data;return p[0]===108 && p[1]===108 && p[2]===108}")
    # D toggles the raw-HU probe; it must track transformed voxel coordinates and signed values.
    page.locator('#axialWrap').scroll_into_view_if_needed();r=page.locator('#axialWrap').bounding_box();x=r['x']+r['width']/2;y=r['y']+r['height']/2
    page.mouse.move(x,y);page.locator('#axialWrap').focus()
    page.evaluate("for(let y=0;y<100;y++)for(let x=0;x<100;x++)rawCurrent.hu[y*100+x]=y*10+x-700")
    page.keyboard.press('d');assert page.locator('#huProbe').is_visible()
    def check_probe():
        assert page.evaluate("""()=>{let [u,v]=axialPoint(huPointer),x=Math.floor(u*meta.shape[2]),y=Math.floor(v*meta.shape[1]);return $('huProbe').textContent===String(rawCurrent.hu[y*meta.shape[2]+x])+' HU'}""")
    check_probe();page.mouse.move(x+25,y+15);check_probe();page.evaluate('zoomAxial(3)');check_probe()
    page.evaluate('setWindow(100,1000)');check_probe()
    page.keyboard.press('d');assert not page.locator('#huProbe').is_visible();assert page.locator('#huProbeToggle').get_attribute('aria-pressed')=='false'
    page.keyboard.press('d');assert page.locator('#huProbe').is_visible()
    page.evaluate('invalidateSlices()');assert not page.locator('#huProbe').is_visible();assert page.evaluate('sliceCache.size===0 && axialLoadedZ===-1');page.evaluate('refreshSlice(42)');page.wait_for_function('axialLoadedZ===42');assert page.locator('#huProbe').inner_text()=='200 HU';page.keyboard.press('d');assert not page.locator('#huProbe').is_visible()
    assert page.evaluate("()=>{let c=$('overviewLabels'),p=project(scopeCam().eye,overview.cam,c.clientWidth,c.clientHeight),d=c.getContext('2d').getImageData(Math.round(p[0]),Math.round(p[1]),1,1).data;return d[0]<20&&d[1]>200&&d[2]>200}")
    print('PASS D-key HU probe: signed HU, zoom, pointer, windowing, slice changes and invalidation')
    print('PASS v0.4: raw slice, cache/prefetch, invalidation, Z/W gestures, HU grayscale, draggable bottom border, projected camera marker')
    page.select_option('#theme','mint');assert page.evaluate("colorToken('--view').every(Number.isFinite)")
    assert page.evaluate("vesselColor(false).map(x=>Math.round(x*255)).join(',')==='209,205,196' && vesselColor(true).every((x,i)=>x===colorToken('--lumen')[i])")
    page.select_option('#theme','violet');assert page.evaluate("vesselColor(false).map(x=>Math.round(x*255)).join(',')==='209,205,196' && vesselColor(true).every((x,i)=>x===colorToken('--lumen')[i])")
    assert page.locator('#paletteEditor,#paletteFile,#theme option[value=custom]').count()==0
    assert page.locator('aside h2').all_text_contents()==['DICOM series','Lumen reconstruction','Navigation route','3D measurement']
    print('PASS fixed overview material across built-in themes; palette and section prefixes removed')
    print('PASS centered zoom, pointer anchor, voxel selection, seed deselection, inspect mode')
    page.click('#distance');page.evaluate('addPick([0,0,50])');assert page.locator('#undoMeasure').is_enabled();page.click('#undoMeasure');assert page.evaluate('picks.length===0');page.evaluate("()=>{addPick([0,0,50]);addPick([10,0,50]);addPick([0,0,50]);addPick([0,20,50])}");assert page.locator('.measurement-row').count()==2;assert '20.00 mm' in page.locator('#measurementList').inner_text()
    assert page.evaluate("()=>{let c=$('overviewLabels'),d=c.getContext('2d').getImageData(0,0,c.width,c.height).data;return d.some((x,i)=>i%4===3&&x>0)}")
    page.click('#angle');page.evaluate("()=>{addPick([10,0,50]);addPick([0,0,50]);addPick([0,10,50])}");assert '90.00 deg' in page.locator('#measurementList').inner_text()
    page.click('#chord');page.evaluate("()=>{addPick([0,0,50]);addPick([0,0,62])}");assert '12.00 mm' in page.locator('#measurementList').inner_text()
    page.click('#section');page.wait_for_function("measurements.length===5");assert '314.00' in page.locator('#sectionData').inner_text();page.click('#section');page.wait_for_function("measurements.length===6");page.locator('.measurement-row').nth(4).get_by_text('View').click();assert 'Section 5' in page.locator('#sectionData').inner_text()
    page.click('#navigateMode');page.locator('#scope').focus();page.keyboard.down('w');page.wait_for_timeout(350);page.keyboard.up('w');assert page.evaluate('freePos!==null && freePos[2]>50');assert page.evaluate("()=>{let c=$('overviewLabels'),p=project(scopeCam().eye,overview.cam,c.clientWidth,c.clientHeight),d=c.getContext('2d').getImageData(Math.round(p[0]),Math.round(p[1]),1,1).data;return d[0]<20&&d[1]>200&&d[2]>200}");page.click('#returnRoute');assert page.evaluate('freePos===null')
    page.click('#undoMeasure');assert page.locator('.measurement-row').count()==5;page.click('#resetMeasure');assert page.locator('.measurement-row').count()==0
    page.click('#resetLayout');assert page.locator('#overviewPort').bounding_box()['height']==400;assert all(page.locator('#'+id).bounding_box()['height']==h for id,h in [('scopePort',400),('axialWrap',320),('sectionContent',320)])
    # New crop control: use real mouse coordinates at magnification 1.
    page.evaluate("()=>{resetCrop();$('slice').max=$('sliceNum').max=99;refreshSlice(42)}");page.wait_for_function('axialLoadedZ===42');page.check('#cropEnabled');page.locator('#axialWrap').scroll_into_view_if_needed();r=page.locator('#axial').bounding_box();page.mouse.move(r['x']+.2*r['width'],r['y']+.25*r['height']);page.mouse.down();page.mouse.move(r['x']+.75*r['width'],r['y']+.8*r['height'],steps=8);page.mouse.up();assert page.evaluate('crop[0][1]>=24 && crop[0][1]<=25 && crop[0][2]>=19 && crop[0][2]<=20 && crop[1][1]>=79 && crop[1][1]<=81 && crop[1][2]>=75 && crop[1][2]<=76'),page.evaluate('crop')
    page.evaluate("()=>{$('cropFirst').value=20;$('cropLast').value=60;updateCropDepth()}");assert page.evaluate('crop[0][0]===20 && crop[1][0]===61');page.check('#smoothVascular');assert page.evaluate("$('smoothVascular').checked")
    page.evaluate("()=>progress(42,'Selecting connected lumen')");assert page.locator('#progressBar').get_attribute('value')=='42';assert '42%' in page.locator('#progressText').inner_text();page.uncheck('#cropEnabled');assert page.locator('#cropControls').is_hidden();assert page.locator('.panelhead span').count()==0
    print('PASS v0.5: crop drag, depth, smoothing toggle, progress and clean panel headings')
    assert page.evaluate('netCalls===0');assert not errors,errors;print('PASS browser DOM: themes, split widths, heights, zoom, persistent line/angle/chord/section measurements, projected labels, WASD dispatch, reset/undo (mock worker and cameras)');b.close()
