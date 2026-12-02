import {calculate,sweep} from './physics.js';
import {betaSweep,rigidityCounts,sensitivity,disorderEnsemble} from './control.js';
import {momentAnalysis} from './moments.js';
import {chengBands} from './cheng.js';
self.onmessage=({data})=>{
  try{
    const progress=message=>postMessage({type:'progress',message}),o={...(data.options||{}),progress};
    const tasks={moments:()=>momentAnalysis(data.settings,data.current,progress),cheng:()=>chengBands(data.settings),sweep:()=>sweep(data.config,data.min,data.max,data.steps,progress),
      betaSweep:()=>betaSweep(data.config,data.betas,o),rigidity:()=>rigidityCounts(data.config,o),sensitivity:()=>sensitivity(data.config,o),disorder:()=>disorderEnsemble(data.config,o),calculate:()=>calculate(data.config,progress)};
    const result=(tasks[data.type]||tasks.calculate)();
    postMessage({type:'result',task:data.type,result});
  }catch(error){postMessage({type:'error',message:error.message});}
};
