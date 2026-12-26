from KinematicTree import *
"""
A tree of Joint objects.
Unlike KinematicTree, this does not have any link geometry connecting the joints.
The point of this class is to represent the types, sizes, and kinematic axes 
specified for the joints: the specific position along and orientation about
this axis will not be considered final in the tree construction algorithm.
"""
class JointSpecificationTree:
    def __init__(self, root: Joint):
        self.Joints = [root]
        self.Children = [[]]
        self.Parents = [-1] # root has no parent

    def addJoint(self, parentIndex : int, newJoint : Joint, relative : bool = True):
        parent = self.Joints[parentIndex]
        if relative:
            newJoint.transformPoseIntoFrame(parent.Pose)
        self.Joints.append(newJoint)
        self.Children.append([])
        self.Parents.append(parentIndex)
        newJointIndex = len(self.Joints)-1
        self.Children[parentIndex].append(newJointIndex)
        return newJointIndex
    
    def depthFirstOrder(self, index : int = 0):
        order = [index]
        for childIndex in self.Children[index]:
            order += self.depthFirstOrder(childIndex)
        return order

    def zHats(self):
        return np.array([joint.Pose.R[:,2] for joint in self.Joints])
    
    def leaves(self):
        return [i for i in range(len(self.Joints)) if len(self.Children[i]) == 0]
    
    def nonLeaves(self):
        return [i for i in range(len(self.Joints)) if len(self.Children[i]) > 0]
    
    def totalLengthLowerBound(self):
        sum = self.Joints[0].neutralLength/2
        for i in range(1,len(self.Joints)):
            p = self.Parents[i]
            parent = self.Joints[p]
            child = self.Joints[i]
            jointLengthBetweenAxes = (parent.neutralLength + child.neutralLength)/2
            distanceBetweenZaxes = shortestDistanceBetweenLines(parent.Pose.t, 
                                                            parent.Pose.R[:,2],
                                                            child.Pose.t, 
                                                            child.Pose.R[:,2])
            sum += max(jointLengthBetweenAxes, distanceBetweenZaxes)
        return sum


def orientJoint(joint : Joint, planeNormal : np.ndarray):
    if np.dot(joint.Pose.R[:,2], planeNormal) < 0:
        joint.reverseZhat()
    joint.pointXhatToward(planeNormal)
    assert(np.dot(joint.Pose.R[:,0], planeNormal) >= -1e-6)
    assert(np.dot(joint.Pose.R[:,2], planeNormal) >= -1e-6)

def roundEndBall(leaf : Joint) -> Ball:
    # A ball around a leaf that also contains the hemisphere on its distal end, which counts for collisions
    # (KinematicTree.isOutward). The hemisphere reaches length/2 + r from the joint's center, past its bounding
    # ball, which only reaches the rim of a flat end: sqrt((length/2)^2 + r^2). A joint with children doesn't
    # need this: the balls of the links leaving it contain a ball of radius r at its distal end. The root's
    # hemisphere is behind it, and the tree only grows forward.
    reach = norm(np.asarray(leaf.DistalDubinsFrame().t) - np.asarray(leaf.Pose.t)) + leaf.r
    return Ball(leaf.Pose.t, max(reach, leaf.boundingRadius()))

"""
Input: 
    jointSpecs, a tree of Joint objects interpreted as specifying their
        types/sizes/etc and kinematic axes (but NOT their specific position 
        along or orientation about those axes) in global coordinates
    r, the tubular radius
    plotSteps (optional), a boolean indicating whether to plot each step
    orientUp (optional), a boolean indicating whether to rotate the tree
        so that planeNormal (direction of growth) is the global Z direction
Output: a KinematicTree object that instantiates the desired kinematics
        as a tubular tree with radius r
"""
def makeTubularKinematicTree(jointSpecs : JointSpecificationTree, plotSteps : bool = False, orientUp : bool = False) -> KinematicTree:
    planeNormal = directionNotOrthogonalToAnyOf(jointSpecs.zHats())
    rootJoint = jointSpecs.Joints[0]
    # Set orientation appropriately
    orientJoint(rootJoint, planeNormal)

    # set up bounding cylinder
    rootBB = jointSpecs.Joints[0].boundingBall()
    boundingCylinder = Cylinder(rootBB.r, rootBB.c - rootBB.r*planeNormal, 
                                planeNormal, 2*rootBB.r)
    
    cylinders = [copy.deepcopy(boundingCylinder)]

    KT = KinematicTree(rootJoint, maxAnglePerElbow=np.pi/10)

    # map from joint indices in jointSpecs to indices in KT 
    jointIndexSpecsToKT = {0:0} 

    for j in jointSpecs.depthFirstOrder():
        if j == 0:
            continue # we already handled the root above

        newJointSpec = jointSpecs.Joints[j]
        parentIndexInKT = jointIndexSpecsToKT[jointSpecs.Parents[j]]

        addedWaypoints = []
        if len(KT.Children[parentIndexInKT]) > 0: 
            # if parent already has other children, 
            # add waypoints routing out of the cylinder
            parentJoint = KT.Joints[parentIndexInKT]
            parentJointBB = parentJoint.boundingBall()
            parentJointBBend = parentJointBB.c + parentJointBB.r*planeNormal
            StartPlane = boundingCylinder.startPlane()
            axisToParent = StartPlane.projectionOfPoint(parentJointBBend) - \
                            boundingCylinder.start
            if np.linalg.norm(axisToParent) < 1e-6:
                axisToParent = boundingCylinder.uhat
            axisToParentDir = axisToParent/np.linalg.norm(axisToParent)

            r = jointSpecs.Joints[j].r
            o1 = boundingCylinder.start + (r + boundingCylinder.r)*axisToParentDir + \
                (4*r + StartPlane.signedDistanceToPoint(parentJointBBend))*planeNormal
            Waypoint1 = Waypoint(r, SE3.Rt(boundingCylinder.orientation(), o1), pathIndex=2)
            
            parentIndexInKT = KT.addJoint(parentIndexInKT, Waypoint1, 
                                    relative=False, fixedPosition=True, 
                                    fixedOrientation=True, safe=False)
            ball1,ball2 = KT.Links[parentIndexInKT].endBoundingBalls2r()
            boundingCylinder.expandToIncludeBall(ball1)
            boundingCylinder.expandToIncludeBall(ball2)
            
            addedWaypoints.append(parentIndexInKT)

            nDist = boundingCylinder.endPlane().signedDistanceToPoint(o1)
            assert(nDist < 0)
            o2 = o1 - nDist*planeNormal
            Waypoint2 = Waypoint(r, SE3.Rt(boundingCylinder.orientation(), o2), pathIndex=2)
            parentIndexInKT = KT.addJoint(parentIndexInKT, Waypoint2, 
                                    relative=False, fixedPosition=True, 
                                    fixedOrientation=True, safe=False)
            boundingCylinder.expandToIncludeBall(Waypoint2.boundingBall()) 

            addedWaypoints.append(parentIndexInKT)

        #     # this call suffices and avoids redundency because
        #     # ball1 here is the same as ball2 from the previous waypoint,
        #     # which is waypoint1's bounding ball. 
        #     # Meanwhile ball2 here is this waypoint bounding ball
        
        orientJoint(newJointSpec, planeNormal)

        jInKT = KT.addJoint(parentIndexInKT, newJointSpec,
                relative=False, fixedPosition=False, fixedOrientation=False, 
                safe=False, endPlane=boundingCylinder.endPlane())

        jointIndexSpecsToKT[j] = jInKT
        
        if plotSteps:
            ax = plt.figure().add_subplot(projection='3d')
            KT.addToPlot(ax)
            boundingCylinder.addToPlot(ax, alpha=0.1)
            boundingCylinder.endPlane().addToPlot(ax, alpha=0.1, 
                                        scale=boundingCylinder.r+5)
            ax.set_aspect('equal')
            plt.axis('off')
            plt.show(block=False)
        
        boundingCylinder.expandToIncludeBall(KT.Joints[jInKT].boundingBall())
        if len(jointSpecs.Children[j]) == 0:
            boundingCylinder.expandToIncludeBall(roundEndBall(KT.Joints[jInKT]))
        ball1,ball2 = KT.Links[jInKT].endBoundingBalls2r()
        boundingCylinder.expandToIncludeBall(ball1)
        boundingCylinder.expandToIncludeBall(ball2)
    
    if orientUp:
        z = planeNormal / np.linalg.norm(planeNormal)
        x = null_space(z.reshape(1,3))[:,0]
        y = np.cross(z,x)
        R = SO3(np.array([x,y,z]).T)
        KT.transformAll(SE3.Rt(R, np.zeros(3)))
    
    for i in range(0, len(KT.Joints)):
        KT.Joints[i].recomputeCollisionCapsules()
    return KT