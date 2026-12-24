// Paired, out-of-fold changes. The interactive full-data network is never used here.
function therapyCharts(changes, comparison='hybrid') {
  const labels={hybrid:'Hybrid',recovery:'GNN + recovery',partial:'Partial',reference:'Reference',
                ridge:'Ridge',tree:'Tree',layer:'Layer',quadratic:'Quadratic',forest:'Forest',no_change:'No change'};
  if(!Object.hasOwn(labels,comparison))throw Error('Unknown comparison');
  const cohorts = [
    ['psoriasis','Psoriasis · week 8','IL-17A/F',4],
    ['AD','Atopic dermatitis · week 12','IL-4/13',9]
  ];
  const programs = {IL17:'IL-17',TNF:'TNF / NF-κB',IFN:'Interferon',T2:'Type 2'};
  const series = {observed:'Measured',type:'Original',hybrid:labels[comparison]};
  const keys = Object.keys(series);
  function format(v) {
    if (!v) return '0';
    const magnitude = Math.abs(v);
    return (v < 0 ? '−' : '+') + (magnitude < .001 ? magnitude.toExponential(1) : magnitude.toFixed(3));
  }
  function chart(label, rows, n) {
    if (rows.length !== n || new Set(rows.map(r=>r.donor)).size !== n ||
        rows.some(r=>! /^(CE|BK)\d+$/.test(r.donor) || keys.some(k=>!Number.isFinite(r[k]))))
      throw Error('Incomplete donor series');
    const values = rows.flatMap(r=>keys.map(k=>r[k]));
    // Round bounds outwards. Reserve space on both sides when a sign is rare.
    const step = 10 ** Math.floor(Math.log10(Math.max(.001,...values.map(Math.abs))/2));
    const lo = Math.min(-1,Math.floor(Math.min(...values)/step))*step;
    const hi = Math.max(1,Math.ceil(Math.max(...values)/step))*step;
    const zero = -100*lo/(hi-lo);
    const bar = v => {
      const span = 100*Math.abs(v)/(hi-lo);
      return '<i style="left:'+(v<0?zero-span:zero)+'%;width:'+span+'%"></i>';
    };
    const header = keys.map(k=>'<th scope="col" class="cv-'+k+'">'+series[k]+'</th>').join('');
    const body = rows.map(r=>{
      const bars = keys.map(k=>bar(r[k])).join('');
      const numbers = keys.map(k=>'<td class="cv-'+k+'" title="'+r[k]+'">'+format(r[k])+'</td>').join('');
      return '<tr><th scope="row">'+r.donor+'</th><td class="cv-bars" aria-hidden="true"><div>'+bars+'</div></td>'+numbers+'</tr>';
    }).join('');
    return '<div class="cv-card"><table style="--zero:'+zero+'%"><caption>'+label+
      '</caption><thead><tr><th scope="col">Donor</th><th class="cv-bars" aria-hidden="true"><div><span>−'+
      Math.abs(lo).toPrecision(2)+'</span><span>+'+hi.toPrecision(2)+'</span></div></th>'+header+
      '</tr></thead><tbody>'+body+'</tbody></table></div>';
  }
  return cohorts.map(([id,title,axis,n])=>{
    const cohort = changes.filter(r=>r.disease===id).map(r=>({...r,hybrid:r[comparison]})).sort((a,b)=>a.donor.localeCompare(b.donor,'en',{numeric:true}));
    const cards = Object.entries(programs).map(([key,label])=>chart(label,cohort.filter(r=>r.program===key),n));
    return '<section><h3>'+title+'</h3><p>'+n+' donors · simulated 90% reduction in the '+axis+
      ' field</p><div class="cv-grid">'+cards.join('')+'</div></section>';
  }).join('');
}
