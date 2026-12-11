// Anonymous visit counter: no cookies, no stored IP addresses.
// Reports to the address in data-host; a local copy, so no outside code runs in the app.
(function(){
  var s=document.currentScript; if(!s) return;
  var app=s.getAttribute('data-app'); if(!app) return;
  if(navigator.doNotTrack==='1'||window.doNotTrack==='1') return;
  if(navigator.webdriver||/bot|crawl|spider|headless/i.test(navigator.userAgent)) return;
  var host=s.getAttribute('data-host'); if(!host) return;
  if(/^(localhost|127\.0\.0\.1|\[::1\])$/.test(location.hostname)) return;
  var url=host+'/e';
  var a=new Uint8Array(12); crypto.getRandomValues(a);
  var sid=Array.prototype.map.call(a,function(b){return ('0'+b.toString(16)).slice(-2)}).join('');
  var ref=''; try{ if(document.referrer){ var h=new URL(document.referrer).hostname; if(h!==location.hostname) ref=h; } }catch(e){}
  var active=0, since=document.visibilityState==='visible'?Date.now():0;
  function secs(){return Math.round((active+(since?Date.now()-since:0))/1000)}
  function ping(){try{navigator.sendBeacon(url,JSON.stringify({t:'ping',app:app,sid:sid,dur:secs()}))}catch(e){}}
  fetch(url,{method:'POST',body:JSON.stringify({t:'view',app:app,sid:sid,path:location.pathname,ref:ref}),credentials:'omit',referrerPolicy:'no-referrer',keepalive:true})
    .then(function(r){return r.json()})
    .then(function(d){window.__labstats=d;window.dispatchEvent(new CustomEvent('labstats',{detail:d}))})
    .catch(function(){});
  document.addEventListener('visibilitychange',function(){
    if(document.visibilityState==='hidden'){ if(since){active+=Date.now()-since; since=0} ping() }
    else since=Date.now();
  });
  window.addEventListener('pagehide',ping);
  setInterval(function(){ if(since) ping() },60000);
})();