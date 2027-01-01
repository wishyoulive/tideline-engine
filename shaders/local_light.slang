// A single diffuse exchange over the visible depth field, in linear
// radiance. Missing directions retain the sky already in the lighting.
// The local coordinates below point right, down and forwards.
float viewDistance(int2 p) {
    float d = sceneDepth.Load(int3(p,0));
    return u.p6.x/((1.0-d)+d*u.p6.x/u.p9.w);
}


// In each azimuth, integrate N dot direction over the blocked range
// from the surface tangent to the highest visible horizon. For angle t
// measured up from the image plane, the integrand is
// (a cos(t) + b sin(t)) cos(t), where (a,b) projects N onto the slice.
// The lower limit cancels the non-angular part of the primitive.
float projectedHorizon(float3 v,float3 n,float nv,float3 d) {
    float sn=clamp(dot(v,d),-1.0,1.0);
    float cs=sqrt(max(1e-6,1.0-sn*sn));
    float nd=dot(n,d);
    float a=clamp((nd-nv*sn)/cs,-1.0,1.0);
    float angle=acos(clamp((nv*cs-a*sn)*rsqrt(max(1e-6,a*a+nv*nv)),-1.0,1.0));
    return max(0.0,a*angle+sn*nd)*smoothstep(0.025,0.125,nd);
}

float3 gatherDiffuse(int2 p, float3 ray, float z, float2 pitch, float3 n,
                     float radius, float3 invSky, int directions, int steps) {
    float3 v=-normalize(ray);
    float nv=saturate(dot(n,v));
    float3 change=0.0;
    [unroll] for (int j=0;j<directions;++j) {
        float a=(float(j)+0.36)*(2.0*PI/float(directions));
        float2 axis=float2(cos(a),sin(a));
        float horizon=0.0;
        float3 light=0.0;
        [unroll] for(int k=0;k<steps;++k) {
            float r=(float(k)+0.44+0.30*frac(j*0.381966))/float(steps);
            int2 offset=int2(round(axis*(1.5+radius*r*r)));
            int2 q=p+offset;
            int2 samplePixel=clamp(q,int2(0),int2(u.p9.xy)-1);
            float sampleZ=viewDistance(samplePixel);
            float4 hit=hdrTex.Load(int3(samplePixel,0));
            float3 delta=ray*(sampleZ-z)+float3(float2(offset)*pitch*sampleZ,0);
            float d2=dot(delta,delta);
            float range=saturate(1.0-d2/(1.25*1.25));
            float weight=projectedHorizon(v,n,nv,delta*rsqrt(max(1e-9,d2)));
            weight*=range*range*saturate((1.0-hit.a)*40.0);
            if (any(q!=samplePixel)) weight=0.0;
            // Only a rise above the previous horizon exposes a new arc.
            // Cap highlights without rotating the hue of reflected light.
            float3 relative=max(0.0,hit.rgb)*invSky;
            float peak=max(relative.x,max(relative.y,relative.z));
            relative*=2.5/max(2.5,peak);
            light+=max(0.0,weight-horizon)*(relative-1.0);
            horizon=max(horizon,weight);
        }
        change+=light;
    }
    return change/float(directions);
}

float3 localDiffuse(int2 p,float z,float3 invSky) {
    if (any(p<1) || any(p>=int2(u.p9.xy)-1)) return 0.0;
    float2 pitch=2.0*u.camRight.w*float2(u.camUp.w,1.0)/u.p9.xy;
    float footprint=pitch.y*z;
    float radius=min(min(112.0,u.p9.y*0.14),0.95/footprint);
    if (z>=26.0 || radius<=3.0) return 0.0;
    float3 ray=float3((float2(p)+0.5-0.5*u.p9.xy)*pitch,1.0);

    // Pick the neighbour with the smaller depth jump on each axis.
    // Cross-screen derivatives alone would tilt normals across silhouettes.
    float west=viewDistance(p-int2(1,0)),east=viewDistance(p+int2(1,0));
    float north=viewDistance(p-int2(0,1)),south=viewDistance(p+int2(0,1));
    float3 dx = abs(z-west)<abs(east-z) ?
        ray*(z-west)+float3(west*pitch.x,0,0) : ray*(east-z)+float3(east*pitch.x,0,0);
    float3 dy = abs(z-north)<abs(south-z) ?
        ray*(z-north)+float3(0,north*pitch.y,0) : ray*(south-z)+float3(0,south*pitch.y,0);
    float edge=max(abs(dx.z),abs(dy.z))/footprint;
    if (edge>=16.0) return 0.0;
    float3 n=normalize(cross(dy,dx));
    float fade=(1.0-smoothstep(15.0,26.0,z))*smoothstep(3.0,9.0,radius);
    fade*=1.0-smoothstep(6.0,16.0,edge);
    float3 exchange = u.skyWeight[6].w>1.5 ?
        gatherDiffuse(p,ray,z,pitch,n,radius,invSky,8,3) :
        gatherDiffuse(p,ray,z,pitch,n,radius,invSky,5,2);
    return (0.85*fade)*max(-1.0,exchange);
}

// Reconstruct in view space. A neighbour across a silhouette must not
// deposit its colour on the foreground. Fade to the original sky if the
// reduced image missed a thin receiver entirely.
float3 filterDiffuse(float2 uv,float z) {
    if (z>=26.0) return 0.0;
    float2 dim=float2(u.skyWeight[7].w,u.skyWeight[8].w);
    float2 at=uv*dim-0.5;
    int2 corner=int2(floor(at));
    float2 f=frac(at);
    float3 light=0.0;
    float sum=0.0;
    float tolerance=0.002+4.0*z*u.camRight.w/dim.y;
    [unroll] for(int i=0;i<4;++i) {
        int2 offset=int2(i&1,i>>1);
        int2 q=clamp(corner+offset,int2(0),int2(dim)-1);
        float4 tap=indirectTex.Load(int3(q,0));
        float2 bilinear=lerp(1.0-f,f,float2(offset));
        float dz=(tap.a-z)/tolerance;
        float weight=bilinear.x*bilinear.y/(1.0+dz*dz);
        sum+=weight;
        light+=tap.rgb*weight;
    }
    return light/max(sum,0.25);
}
