#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
struct Params {int n;float h,dt,G,baseWeight,stageWeight,diss,mask;};
static float maskRadius=0;
void setInnerMask(float value){maskRadius=value;}
static id<MTLDevice> gpu;
static id<MTLCommandQueue> queue;
static id<MTLComputePipelineState> pipeline,fillPipeline,restrictionPipeline;
static id<MTLBuffer> buffers[3];
static int grid;
void *start(const char *path, int n, const float *initial) {
    @autoreleasepool {
        gpu=MTLCreateSystemDefaultDevice();
        if(!gpu){fprintf(stderr,"No Metal device\n");return NULL;}
        NSError *error=nil;
        NSString *src=[NSString stringWithContentsOfFile:[NSString stringWithUTF8String:path] encoding:NSUTF8StringEncoding error:&error];
        MTLCompileOptions *options=[MTLCompileOptions new];
        options.mathMode=MTLMathModeSafe;
        const char *form=getenv("OSCILLON_LAPSE_FORM");
        const char *geodesic=getenv("OSCILLON_GEODESIC");
        options.preprocessorMacros=@{@"DIRECT_LAPSE":@(form && strcmp(form,"direct")==0),
                                     @"GEODESIC_LAPSE":@(geodesic && strcmp(geodesic,"1")==0)};
        id<MTLLibrary> lib=[gpu newLibraryWithSource:src options:options error:&error];
        if(!lib){fprintf(stderr,"%s\n",error.localizedDescription.UTF8String);return NULL;}
        pipeline=[gpu newComputePipelineStateWithFunction:[lib newFunctionWithName:@"step"] error:&error];
        if(!pipeline){fprintf(stderr,"%s\n",error.localizedDescription.UTF8String);return NULL;}
        fillPipeline=[gpu newComputePipelineStateWithFunction:[lib newFunctionWithName:@"prolong"] error:&error];
        restrictionPipeline=[gpu newComputePipelineStateWithFunction:[lib newFunctionWithName:@"restrictGrid"] error:&error];
        if(!fillPipeline||!restrictionPipeline){fprintf(stderr,"%s\n",error.localizedDescription.UTF8String);return NULL;}
        queue=[gpu newCommandQueue];grid=n;
        NSUInteger bytes=(NSUInteger)n*n*n*23*sizeof(float);
        buffers[0]=[gpu newBufferWithBytes:initial length:bytes options:MTLResourceStorageModeShared];
        for(int i=1;i<3;i++)buffers[i]=[gpu newBufferWithLength:bytes options:MTLResourceStorageModeShared];
        if(!buffers[0]||!buffers[1]||!buffers[2])return NULL;
        return buffers[0].contents;
    }
}
int advance(float h,float dt,float G,float diss,int steps) {
  @autoreleasepool{
    id<MTLCommandBuffer> cmd=[queue commandBuffer];
    const float a[3]={0,.75f,1.f/3},b[3]={1,.25f,2.f/3};
    size_t size=(size_t)grid*grid*grid;
    for(int k=0;k<steps;k++)for(int j=0;j<3;j++){
        struct Params p={grid,h,dt,G,a[j],b[j],diss,maskRadius};
        id<MTLComputeCommandEncoder> enc=[cmd computeCommandEncoder];
        [enc setComputePipelineState:pipeline];
        [enc setBuffer:buffers[j] offset:0 atIndex:0];
        [enc setBuffer:buffers[0] offset:0 atIndex:1];
        [enc setBuffer:buffers[(j+1)%3] offset:0 atIndex:2];
        [enc setBytes:&p length:sizeof(p) atIndex:3];
        [enc dispatchThreads:MTLSizeMake(size,1,1) threadsPerThreadgroup:MTLSizeMake(64,1,1)];
        [enc endEncoding];
    }
    [cmd commit];[cmd waitUntilCompleted];
    if(cmd.error){fprintf(stderr,"%s\n",cmd.error.localizedDescription.UTF8String);return 1;}
    return 0;
  }
}

// Parent/child stages are synchronized by subcycling. The fourth buffer retains
// the parent's beginning-of-step data until both child steps have finished.
static id<MTLBuffer> levbuf[6][4];
static int levN[6], origin[6][3], levels;
struct Transfer {int nc,nf,cx,cy,cz;float timeFraction;};
int addLevel(int lev,int n,int cx,int cy,int cz,const float *initial){
    if(lev<0||lev>=6)return 1;
    NSUInteger bytes=(NSUInteger)n*n*n*23*sizeof(float);
    levN[lev]=n;origin[lev][0]=cx;origin[lev][1]=cy;origin[lev][2]=cz;
    if(lev==0){
        for(int i=0;i<3;i++)levbuf[lev][i]=buffers[i];
    }else{
        levbuf[lev][0]=[gpu newBufferWithBytes:initial length:bytes options:MTLResourceStorageModeShared];
        for(int i=1;i<3;i++)levbuf[lev][i]=[gpu newBufferWithLength:bytes options:MTLResourceStorageModeShared];
    }
    levbuf[lev][3]=[gpu newBufferWithLength:bytes options:MTLResourceStorageModeShared];
    for(int i=0;i<4;i++)if(!levbuf[lev][i])return 1;
    levels=lev+1;return 0;
}
void *levelState(int lev){return levbuf[lev][0].contents;}
static void dispatch(id<MTLComputeCommandEncoder> enc,int n){
    [enc dispatchThreads:MTLSizeMake((NSUInteger)n*n*n,1,1) threadsPerThreadgroup:MTLSizeMake(64,1,1)];
    [enc endEncoding];
}
static void nested(id<MTLCommandBuffer> cmd,int lev,float h,float dt,float G,float diss,float frac){
    const float a[3]={0,.75f,1.f/3},b[3]={1,.25f,2.f/3},c[3]={1,.5f,1};
    int n=levN[lev];
    for(int j=0;j<3;j++){
        struct Params p={n,h,dt,G,a[j],b[j],diss,maskRadius};
        id<MTLComputeCommandEncoder> enc=[cmd computeCommandEncoder];
        [enc setComputePipelineState:pipeline];
        [enc setBuffer:levbuf[lev][j] offset:0 atIndex:0];
        [enc setBuffer:levbuf[lev][0] offset:0 atIndex:1];
        [enc setBuffer:levbuf[lev][j+1] offset:0 atIndex:2];
        [enc setBytes:&p length:sizeof(p) atIndex:3];dispatch(enc,n);
        if(lev>0){
            struct Transfer t={levN[lev-1],n,origin[lev][0],origin[lev][1],origin[lev][2],frac+.5f*c[j]};
            enc=[cmd computeCommandEncoder];[enc setComputePipelineState:fillPipeline];
            [enc setBuffer:levbuf[lev-1][3] offset:0 atIndex:0];
            [enc setBuffer:levbuf[lev-1][0] offset:0 atIndex:1];
            [enc setBuffer:levbuf[lev][j+1] offset:0 atIndex:2];
            [enc setBytes:&t length:sizeof(t) atIndex:3];dispatch(enc,n);
        }
    }
    id<MTLBuffer> swap=levbuf[lev][0];levbuf[lev][0]=levbuf[lev][3];levbuf[lev][3]=swap;
    if(lev+1<levels){
        nested(cmd,lev+1,h/2,dt/2,G,diss,0);
        nested(cmd,lev+1,h/2,dt/2,G,diss,.5f);
        struct Transfer t={n,levN[lev+1],origin[lev+1][0],origin[lev+1][1],origin[lev+1][2],0};
        id<MTLComputeCommandEncoder> enc=[cmd computeCommandEncoder];[enc setComputePipelineState:restrictionPipeline];
        [enc setBuffer:levbuf[lev+1][0] offset:0 atIndex:0];[enc setBuffer:levbuf[lev][0] offset:0 atIndex:1];
        [enc setBytes:&t length:sizeof(t) atIndex:2];dispatch(enc,n);
    }
}
int advanceLevels(float h,float dt,float G,float diss,int steps){
    @autoreleasepool{
        id<MTLCommandBuffer> cmd=[queue commandBuffer];
        for(int i=0;i<steps;i++)nested(cmd,0,h,dt,G,diss,0);
        [cmd commit];[cmd waitUntilCompleted];
        if(cmd.error){fprintf(stderr,"%s\n",cmd.error.localizedDescription.UTF8String);return 1;}
        return 0;
    }
}
