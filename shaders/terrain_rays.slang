// Only built into pipelines on a device with KHR_ray_query enabled.
// The ordinary terrain entry points remain free of ray capabilities.
#define TL_TERRAIN_RAYS 1
#include "terrain.slang"
