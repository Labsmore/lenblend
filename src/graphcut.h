/*
 * Copyright (C) 2011-2017 Mikolaj Leszczynski
 *
 * This file is part of Enblend.
 *
 * Enblend is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * Enblend is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with Enblend; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 */
#ifndef GRAPHCUT_H
#define GRAPHCUT_H

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <queue>
#include <unordered_set>
#include <utility>

#include <vigra/bordertreatment.hxx>
#include <vigra/combineimages.hxx>
#include <vigra/contourcirculator.hxx>
#include <vigra/copyimage.hxx>
#include <vigra/functorexpression.hxx>
#include <vigra/imageiterator.hxx>
#include <vigra/inspectimage.hxx>
#include <vigra/mathutil.hxx>
#include <vigra/numerictraits.hxx>
#include <vigra/seededregiongrowing.hxx>
#include <vigra/stdconvolution.hxx>
#include <vigra/transformimage.hxx>

#include "rect2d.hxx"
#include "stride.hxx"

#include "common.h"
#include "maskcommon.h"
#include "masktypedefs.h"
#include "nearest.h"


using namespace vigra::functor;


#define BIT_MASK_DIR 0x03
#define BIT_MASK_OPDIR 0x02
#define BIT_MASK_OPEN 0x04
#define BIT_MASK_DIVIDE 0x0F

#define LABEL_NONE 0
#define LABEL_LEFT 1
#define LABEL_RIGHT 2


//#define DEBUG_GRAPHCUT

#define OLD_VERSION


namespace enblend
{
    template <class T>
    inline void hash_combine(std::size_t & seed, const T & value)
    {
        std::hash<T> hasher;
        seed ^= hasher(value) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
    }

    struct pointHash
    {
        std::size_t operator()(const vigra::Point2D& p) const
        {
            std::size_t seed = 0;

            hash_combine(seed, p.x);
            hash_combine(seed, p.y);

            return seed;
        }
    };


    class CheckpointPixels
    {
    public:
        std::unordered_set<vigra::Point2D, pointHash> top, bottom;

        void clear()
        {
            top.clear();
            bottom.clear();
        }
    };

#ifndef OLD_VERSION
    struct SeamSegment {
        SeamSegment(std::pair<vigra::Point2D, vigra::Point2D>&& endPoints) : endPoints_(std::move(endPoints)), isOverlap_(true) {}
        SeamSegment(std::vector<vigra::Point2D>&& dualPath) : dualPath_(std::move(dualPath)), isOverlap_(false) {}

        std::pair<vigra::Point2D, vigra::Point2D> endPoints_; // in the image
        std::vector<vigra::Point2D> dualPath_; // in the dual
        bool isOverlap_; // if true, we expect endpoints, otherwise we expect a seamline
    };

    // convert an 8-connected path to a 4-connected path and deduplicate
    // consecutive points.  This works independently of wether the path is
    // strided or not -- the result will replicate the input.
    std::vector<vigra::Point2D> to_unique4connected(const std::vector<vigra::Point2D>& path8) {
        if (path8.size() < 2) return path8;
        std::vector<vigra::Point2D> path4;
        path4.reserve(2 * path8.size()); // large, but we never need to realloc
        vigra::Point2D prev = path8.front();
        path4.push_back(prev);
        for (size_t i = 1; i < path8.size(); i++) {
            const vigra::Point2D curr = path8[i];
            if (prev == curr) continue;
            const vigra::Diff2D step = prev - curr;
            if (step.x != 0 && step.y != 0) {
                path4.push_back({ prev.x, curr.y });
            }
            path4.push_back(curr);
            prev = curr;
        }
        return path4;
    }


    vigra::Point2D toDual(const vigra::Point2D& p) {
        const int stride = 2;
        return vigra::Point2D(p * stride - vigra::Diff2D(1, 1));
    }
#endif

    // Starting at the upper left corner of the mask, we walk around the
    // perimeter in a CW manner.  We tabulate the transitions from white to
    // black (ignoring the equal number of black-white transitions), to serve
    // as seam line entry points.
    template <typename IteratorType, typename ImageType>
    std::vector<std::pair<IteratorType, IteratorType>> findSeamEntryPoints(ImageType& nft) {
        typedef vigra::CrackContourCirculator<IteratorType> Circulator;

        IteratorType nftIter = nft.upperLeft();
        Circulator circ(nftIter + vigra::Diff2D(1, 0), vigra::FourNeighborCode::South);
        const Circulator end(nftIter + vigra::Diff2D(1, 0), vigra::FourNeighborCode::South);

        IteratorType previous = circ.outerPixel();
        std::vector<std::pair<IteratorType, IteratorType>> whiteBlackTransitions;

        do {
            circ++;
            if (nft.accessor()(previous) > nft.accessor()(circ.outerPixel())) {
                whiteBlackTransitions.push_back({previous, circ.outerPixel()});
            }
            previous = circ.outerPixel();
        } while (circ != end);

        return whiteBlackTransitions;
    }


    template <typename Circulator, typename IteratorType>
    Circulator getCirculator(const std::pair<IteratorType, IteratorType>& entryPoint) {
        const vigra::Diff2D dir = entryPoint.second - entryPoint.first;
        if (dir.x != 0) {
            if (entryPoint.second.x < entryPoint.first.x)
                return Circulator(entryPoint.second, vigra::FourNeighborCode::East);
            else 
                return Circulator(entryPoint.second, vigra::FourNeighborCode::West);
        } else if (dir.y != 0) {
            if (entryPoint.second.y < entryPoint.first.y)
                return Circulator(entryPoint.second, vigra::FourNeighborCode::South);
            else
                return Circulator(entryPoint.second, vigra::FourNeighborCode::North);
        }
        else {
            throw std::logic_error("This should not happen, circ should only make steps in x dir or y dir");
        }
    }


#ifdef OLD_VERSION
    template <typename IteratorType, typename MaskPixelType>
    std::vector<vigra::Point2D> getInterPointList(const std::vector<std::pair<IteratorType, IteratorType>>& seamEntryPoints, 
                                                  IMAGETYPE<MaskPixelType>& nft, 
                                                  const IMAGETYPE<MaskPixelType>& overlap, 
                                                  const vigra::Rect2D& iBB) {
        typedef vigra::CrackContourCirculator<IteratorType> Circulator;
        typedef vigra::NumericTraits<MaskPixelType> MaskPixelTraits;

        std::vector<vigra::Point2D> interPointList;
        IteratorType previous;
        bool offTheBorder = false;
        bool inOverlap = false;
        vigra::Point2D intermediatePoint;

       if (seamEntryPoints.empty()) return {};
        const auto& entryPoint = seamEntryPoints[0];  // temporary solution: always take the first

        Circulator circ = getCirculator<Circulator>(entryPoint);

        while (true) {
            circ++;
            intermediatePoint = circ.outerPixel() - nft.upperLeft();
            if (!offTheBorder && !(nft.accessor()(circ.outerPixel()) == MaskPixelTraits::max() / 2)) {
                offTheBorder = true;
                const vigra::Point2D dualGraphPoint = vigra::Point2D(intermediatePoint * 2 - vigra::Diff2D(1, 1));
                if (intermediatePoint.x >= 0 &&
                    intermediatePoint.y >= 0 &&
                    intermediatePoint.x < iBB.lowerRight().x &&
                    intermediatePoint.y < iBB.lowerRight().y) {
                    interPointList.push_back(dualGraphPoint);
                }

#ifdef DEBUG_GRAPHCUT
                std::cout << "Start point: " << dualGraphPoint << std::endl;
#endif
            }

            if (offTheBorder) {
                if (!inOverlap && overlap[intermediatePoint] == MaskPixelTraits::max()) {
                    inOverlap = true;
                    const vigra::Point2D dualGraphPoint = vigra::Point2D(intermediatePoint * 2 - vigra::Diff2D(1, 1));
                    if (!interPointList.empty() &&
                        *(interPointList.begin()) != dualGraphPoint &&
                        intermediatePoint.x >= 0 &&
                        intermediatePoint.y >= 0) {
                        interPointList.push_back(dualGraphPoint);
                    }

#ifdef DEBUG_GRAPHCUT
                    std::cout << "Entering overlap: " << dualGraphPoint << std::endl;
#endif
                }

                if (inOverlap &&
                    overlap[intermediatePoint] == MaskPixelTraits::zero() &&
                    nft.accessor()(circ.outerPixel()) != MaskPixelTraits::max() / 2) {
                    inOverlap = false;
                    const vigra::Point2D dualGraphPoint = vigra::Point2D(intermediatePoint * 2 - vigra::Diff2D(1, 1));
                    if (intermediatePoint.x >= 0 && intermediatePoint.y >= 0) {
                        interPointList.push_back(dualGraphPoint);
                    }

#ifdef DEBUG_GRAPHCUT
                    std::cout << "Leaving overlap: " << dualGraphPoint << std::endl;
#endif
                }

                if (nft.accessor()(circ.outerPixel()) == MaskPixelTraits::max() / 2) {
                    const vigra::Point2D dualGraphPoint = vigra::Point2D((previous - nft.upperLeft()) * 2 - vigra::Diff2D(1, 1));
                    if (!interPointList.empty() &&
                        *(interPointList.rbegin()) != dualGraphPoint &&
                        intermediatePoint.x >= 0 &&
                        intermediatePoint.y >= 0) {
                        interPointList.push_back(dualGraphPoint);
                    }

#ifdef DEBUG_GRAPHCUT
                    std::cout << "Endpoint reached: " << dualGraphPoint << std::endl;
#endif
                    break;
                }
            }
            previous = circ.outerPixel();
        }

        return interPointList;
    }

#else
    template <typename IteratorType, typename MaskPixelType>
    std::vector<std::vector<SeamSegment>> getSeamLines(const std::vector<std::pair<IteratorType, IteratorType>>& seamEntryPoints, 
                                                       IMAGETYPE<MaskPixelType>& nft, 
                                                       const IMAGETYPE<MaskPixelType>& overlap, 
                                                       const vigra::Rect2D& iBB) {
        typedef vigra::CrackContourCirculator<IteratorType> Circulator;
        typedef vigra::NumericTraits<MaskPixelType> MaskPixelTraits;
        std::vector<vigra::Point2D> dualPath;
        std::vector<std::vector<SeamSegment>> seamLines;
        for (const auto& entryPoint : seamEntryPoints) {
            auto circ = getCirculator<Circulator, IteratorType>(entryPoint);
    
            IteratorType previous;
            vigra::Point2D segmentStart;
            bool offTheBorder = false;
            bool inOverlap = false;
    
            std::vector<SeamSegment> seamLine;
    
            while (true) {
                circ++;
                const vigra::Point2D intermediatePoint = vigra::Point2D(circ.outerPixel() - nft.upperLeft());
                const vigra::Point2D dualGraphPoint = toDual(intermediatePoint);
                dualPath.push_back(dualGraphPoint);
                if (!offTheBorder && !(nft.accessor()(circ.outerPixel()) == MaskPixelTraits::max() / 2)) {
                    offTheBorder = true;
                    segmentStart = dualGraphPoint;
                    dualPath.clear();
                    dualPath.push_back(dualGraphPoint);
    
#ifdef DEBUG_GRAPHCUT
                    std::cout << "Start point: " << dualGraphPoint << std::endl;
#endif
                }
    
                if (offTheBorder) {
                    if (!inOverlap && overlap[intermediatePoint] == MaskPixelTraits::max()) {
                        inOverlap = true;
    
                        segmentStart = dualGraphPoint;
    
                        if (dualPath.size() > 1) { // more than this point
                            seamLine.push_back(SeamSegment(to_unique4connected(dualPath)));
                        }
                        dualPath.clear();
                        dualPath.push_back(dualGraphPoint);
    
#ifdef DEBUG_GRAPHCUT
                        std::cout << "Entering overlap: " << dualGraphPoint << std::endl;
#endif
                    }
    
                    if (inOverlap &&
                        overlap[intermediatePoint] == MaskPixelTraits::zero() &&
                        nft.accessor()(circ.outerPixel()) != MaskPixelTraits::max() / 2) {
                        inOverlap = false;
    
                        if (segmentStart != dualGraphPoint) {
                            seamLine.push_back(SeamSegment(std::pair(segmentStart, dualGraphPoint)));
                        }
                        segmentStart = dualGraphPoint;
    
                        dualPath.clear();
                        dualPath.push_back(dualGraphPoint);
#ifdef DEBUG_GRAPHCUT
                        std::cout << "Leaving overlap: " << dualGraphPoint << std::endl;
#endif
                    }
    
                    if (nft.accessor()(circ.outerPixel()) == MaskPixelTraits::max() / 2) {
                        const vigra::Point2D prevDualGraphPoint = toDual(vigra::Point2D(previous - nft.upperLeft()));

                        if (inOverlap) {
                            if (segmentStart != prevDualGraphPoint) {
                                seamLine.push_back(SeamSegment(std::pair(segmentStart, prevDualGraphPoint)));
                            }
                        }
                        else {
                            if (dualPath.size() > 1) { // we have already appended one point 
                                dualPath.pop_back(); // remove the current out of bounds point
                                seamLine.push_back(SeamSegment(to_unique4connected(dualPath)));
                            }
                        }
    
#ifdef DEBUG_GRAPHCUT
                        std::cout << "Endpoint reached: " << prevDualGraphPoint << std::endl;
#endif
                        break;
                    }
                }
                previous = circ.outerPixel();
            }
            if (!seamLine.empty()) {
                seamLines.push_back(std::move(seamLine));
            }
        }
        return seamLines;
    }
#endif


    template<class MaskImageIterator, class MaskAccessor,
             class MaskPixelType, class DestImageIterator, class DestAccessor>
#ifdef OLD_VERSION
    std::vector<vigra::Point2D> findIntermediatePoints(
#else
    std::vector<std::vector<SeamSegment>> findSegments(
#endif
                           MaskImageIterator mask1_upperleft, MaskImageIterator mask1_lowerright,
                           MaskAccessor ma1, MaskImageIterator mask2_upperleft, MaskAccessor ma2,
                           DestImageIterator dest_upperleft, DestAccessor da,
                           nearest_neighbor_metric_t& norm, boundary_t& boundary,
                           const vigra::Rect2D& iBB)
    {
        typedef vigra::NumericTraits<MaskPixelType> MaskPixelTraits;
        typedef typename IMAGETYPE<MaskPixelType>::traverser IteratorType;
        IMAGETYPE<MaskPixelType> nftTempImg(mask1_lowerright - mask1_upperleft + vigra::Diff2D(2, 2));
        IMAGETYPE<MaskPixelType> nft(iBB.lowerRight() - iBB.upperLeft() + vigra::Diff2D(2, 2));
        IMAGETYPE<MaskPixelType> overlap(iBB.lowerRight() - iBB.upperLeft() + vigra::Diff2D(2, 2));

        vigra::initImage(vigra::destImageRange(nftTempImg), MaskPixelTraits::max() / 2);
        vigra::initImage(vigra::destImageRange(nft), MaskPixelTraits::max() / 2);

        nearestFeatureTransform(vigra::srcIterRange(mask1_upperleft, mask1_lowerright, ma1),
                                vigra::srcIter(mask2_upperleft, ma2),
                                vigra::destIter(nftTempImg.upperLeft() + vigra::Diff2D(1, 1)),
                                norm, boundary);

        vigra::copyImage(vigra::srcIterRange(nftTempImg.upperLeft() + vigra::Diff2D(1, 1), nftTempImg.lowerRight() - vigra::Diff2D(1, 1)),
                         vigra::destIter(dest_upperleft, da));

        vigra::copyImage(vigra_ext::apply(iBB, vigra::srcIterRange(nftTempImg.upperLeft() + vigra::Diff2D(1, 1),
                                                                   nftTempImg.lowerRight() - vigra::Diff2D(1, 1))),
                         vigra::destIter(nft.upperLeft() + vigra::Diff2D(1, 1)));

        vigra::omp::combineTwoImages(vigra_ext::apply(iBB, vigra::srcIterRange(mask1_upperleft, mask1_lowerright, ma1)),
                                     vigra_ext::apply(iBB, vigra::srcIter(mask2_upperleft, ma2)),
                                     vigra::destIter(overlap.upperLeft() + vigra::Diff2D(1, 1)),
                                     ifThenElse(Arg1() && Arg2(),
                                                Param(MaskPixelTraits::max()),
                                                Param(MaskPixelTraits::zero())));

#ifdef DEBUG_GRAPHCUT
        exportImage(srcImageRange(nftTempImg), vigra::ImageExportInfo("./debug/nft-orig.tif").setPixelType("UINT8"));
        exportImage(srcImageRange(nft), vigra::ImageExportInfo("./debug/nfttotal.tif").setPixelType("UINT8"));
        exportImage(srcImageRange(overlap), vigra::ImageExportInfo("./debug/overlap.tif").setPixelType("UINT8"));
#endif

        const auto seamEntryPoints = findSeamEntryPoints<IteratorType>(nft);

#ifdef OLD_VERSION
        return getInterPointList(seamEntryPoints, nft, overlap, iBB) ;
#else
        return getSeamLines(seamEntryPoints, nft, overlap, iBB);
#endif
    }

    template<class MaskPixelType>
    struct OutputLabelingFunctor
    {
    public:
        OutputLabelingFunctor(std::unordered_set<vigra::Point2D, pointHash>* a_,
                              std::unordered_set<vigra::Point2D, pointHash>* b_,
                              vigra::Point2D offset_) :
            left(a_), right(b_), offset(offset_) {}

        MaskPixelType operator()(const vigra::Diff2D& a_point) const
        {
            vigra::Point2D point(a_point);
            // add border to detect seams close to border
            point -= vigra::Point2D(1,1);

            if(left->find(point) != left->end())
                return LABEL_LEFT;
            else if (right->find(point) != right->end())
                return LABEL_RIGHT;
            else
                return LABEL_NONE;
        }

    protected:
        std::unordered_set<vigra::Point2D, pointHash>* left;
        std::unordered_set<vigra::Point2D, pointHash>* right;
        vigra::Point2D offset;
    };

    template<class MaskPixelType>
    struct CutPixelsFunctor
    {
    public:
        CutPixelsFunctor(std::unordered_set<vigra::Point2D, pointHash>* a_,
                         std::unordered_set<vigra::Point2D, pointHash>* b_) :
            left(a_), right(b_){}

        MaskPixelType operator()(const vigra::Diff2D& pos2, const MaskPixelType& a2) const
        {
            vigra::Point2D pos(pos2);
            if(left->find(pos) != left->end() && right->find(pos) != right->end())
                return 164;
            else if (left->find(*pos) != left->end())
                return 64;
            else if (right->find(*pos) != right->end())
                return 255;
            else return 0;
        }

    protected:
        std::unordered_set<vigra::Point2D, pointHash>* left;
        std::unordered_set<vigra::Point2D, pointHash>* right;
    };

    template<class MaskPixelType>
    struct CountFunctor
    {
    public:
        CountFunctor(long* c, long* c2) : color(c), count(c2) {}

        MaskPixelType operator()(const MaskPixelType& arg1, const MaskPixelType& arg2) const
        {
            if (arg1 == LABEL_LEFT && arg2 == 255) {
                (*color)++;
            }
            if (arg1 == LABEL_LEFT) {
                (*count)++;
            }
            return arg1;
        }

        long* color;
        long* count;
    };


    template <class SrcImageIterator, class SrcAccessor, class DestImageIterator,
              class DestAccessor, class MaskImageIterator, class MaskAccessor>
    inline void
    graphCut(vigra::triple<SrcImageIterator, SrcImageIterator, SrcAccessor> src1,
             vigra::pair<SrcImageIterator, SrcAccessor> src2,
             vigra::pair<DestImageIterator, DestAccessor> dest,
             vigra::triple<MaskImageIterator, MaskImageIterator, MaskAccessor> mask1,
             vigra::pair<MaskImageIterator, MaskAccessor> mask2,
             nearest_neighbor_metric_t norm, boundary_t boundary, const vigra::Rect2D& iBB)
    {
        graphCut(src1.first, src1.second, src1.third,
                 src2.first, src2.second,
                 dest.first, dest.second,
                 mask1.first, mask1.second, mask1.third,
                 mask2.first, mask2.second,
                 norm, boundary, iBB);
    }


    void getNeighbourList(vigra::Point2D src, vigra::Point2D* list,
                          vigra::Diff2D bounds, const CheckpointPixels& srcDestPoints)
    {
        // return neighbour points from top to left in clockwise order
        bool check = false;
        if (src.y == 1) {
            list[0] = vigra::Point2D(-1, -1);
            check = true;
        } else {
            list[0] = src(0, -2);
        }

        if (src.x == bounds.x - 1) {
            list[1] = vigra::Point2D(-1, -1);
            check = true;
        } else {
            list[1] = src(2, 0);
        }

        if (src.y == bounds.y - 1) {
            list[2] = vigra::Point2D(-1, -1);
            check = true;
        } else {
            list[2] = src(0, 2);
        }

        if (src.x == 1) {
            list[3] = vigra::Point2D(-1, -1);
            check = true;
        } else {
            list[3] = src(-2, 0);
        }

        if (srcDestPoints.bottom.find(src) != srcDestPoints.bottom.end()) {
            list[0] = vigra::Point2D(-20, -20);
            list[1] = vigra::Point2D(-20, -20);
            list[2] = vigra::Point2D(-20, -20);
            list[3] = vigra::Point2D(-20, -20);
        }

        if (check) {
            if (srcDestPoints.bottom.find(src) != srcDestPoints.bottom.end() ||
                srcDestPoints.bottom.find(src(1, 0)) != srcDestPoints.bottom.end() ||
                srcDestPoints.bottom.find(src(1, 1)) != srcDestPoints.bottom.end() ||
                srcDestPoints.bottom.find(src(0, 1)) != srcDestPoints.bottom.end()) {
                if (list[1] == vigra::Point2D(-1, -1)) {
                    list[1] = vigra::Point2D(-20, -20);
                } else if (list[2] == vigra::Point2D(-1, -1)) {
                    list[2] = vigra::Point2D(-20, -20);
                } else if (list[3] == vigra::Point2D(-1, -1)) {
                    list[3] = vigra::Point2D(-20, -20);
                }
            }
        }
    }


    void
    getNeighbourList(CheckpointPixels* srcDestPoints,
                     std::unordered_set<vigra::Point2D, pointHash>::iterator* auxList1,
                     std::unordered_set<vigra::Point2D, pointHash>::iterator* auxList2)
    {
        *auxList1 = srcDestPoints->top.begin();
        *auxList2 = srcDestPoints->top.end();
    }


    // a path from pt to any point in the top-set
    template <class ImageType>
    std::vector<vigra::Point2D> tracePath(const vigra::Point2D pt, const ImageType& img,
                                          const CheckpointPixels& srcDestPoints)
    {
        std::vector<vigra::Point2D> vec;
        vigra::Point2D current = pt;
        vec.push_back(pt);
        do {
            switch (img[current(1, 1)] & BIT_MASK_DIR) {
            case 0:
                vec.push_back(current(0, -2));
                break;
            case 1:
                vec.push_back(current(2, 0));
                break;
            case 2:
                vec.push_back(current(0, 2));
                break;
            case 3:
                vec.push_back(current(-2, 0));
                break;
            default:
#ifdef DEBUG_GRAPHCUT
                std::cout << "path tracing error" << std::endl;
#endif
                break;
            }
            current = vec.back();
        } while (srcDestPoints.top.find(current) == srcDestPoints.top.end());

        return vec;
    }


    template <class ImageType>
    unsigned int getEdgeWeight(int dir, vigra::Point2D pt, ImageType* img, bool endpt, vigra::Diff2D bounds)
    {
        if (!endpt) {
            switch (dir) {
            case 0:
                return (*img)[pt(1, 0)];
            case 1:
                return (*img)[pt(2, 1)];
            case 2:
                return (*img)[pt(1, 2)];
            case 3:
                return (*img)[pt(0, 1)];
            }
        } else {
            if (pt.y == 1) {
                return (*img)[pt(1, 0)];
            } else if (pt.x == bounds.x - 2) {
                return (*img)[pt(2, 1)];
            } else if (pt.y == bounds.y - 2) {
                return (*img)[pt(1, 2)];
            } else if (pt.x == 1) {
                return (*img)[pt(0, 1)];
            }
        }

        return 0;
    }


    // -10/-10 and -20/-20 are magic values and don't refer to that literal
    // position.  -10/-10 identifies the starting point, -20/-20 a/the target
    // point.
    template <class ImageType, class GradientImageType, class MaskPixelType>
    std::vector<vigra::Point2D>
    A_star(const vigra::Point2D srcpt, const vigra::Point2D destpt, ImageType* img,
           const GradientImageType& gradientX, const GradientImageType& gradientY,
           vigra::Diff2D bounds, CheckpointPixels* srcDestPoints,
           const std::unordered_set<vigra::Point2D, pointHash>& visited)
    {
        MaskPixelType zeroVal = vigra::NumericTraits<MaskPixelType>::zero();
        long score = 0;
        long totalScore = 0;
        const auto costcomparer = [&img, &totalScore](const vigra::Point2D& a, const vigra::Point2D& b)->bool {
            if (a == vigra::Point2D(-20, -20)) {
                return totalScore > (*img)[b];
            } else if (b == vigra::Point2D(-20, -20)) {
                return (*img)[a] > totalScore;
            }
            return (*img)[a] > (*img)[b];
        };
        typedef std::priority_queue<vigra::Point2D, std::vector<vigra::Point2D>, decltype(costcomparer)> Queue;
        Queue openset(costcomparer);
        long iterCount = 0;
        int gradientA;
        int gradientB;
        bool scoreIsBetter;
        bool pushToList;
        bool destOpen = false;
        vigra::Point2D list[4];
        vigra::Point2D current;
        vigra::Point2D neighbour;
        vigra::Point2D destNeighbour;
        std::unordered_set<vigra::Point2D, pointHash>::iterator auxListBegin;
        std::unordered_set<vigra::Point2D, pointHash>::iterator auxListEnd;
        openset.push(srcpt);

        while (!openset.empty()) {
            current = openset.top();
            openset.pop();
            iterCount++;
            if (current == destpt) {
#ifdef DEBUG_GRAPHCUT
                std::cout << "Graphcut completed after visiting " << iterCount << " nodes" << std::endl;
#endif
                // we walk back from 'current' to one point in the starting
                // point set, such that the result path is in reversed order
                return tracePath<ImageType>(destNeighbour, *img, *srcDestPoints);
            }

            if (current == vigra::Point2D(-10, -10)) {
                getNeighbourList(srcDestPoints, &auxListBegin, &auxListEnd);
            } else {
                getNeighbourList(current, list, bounds, *srcDestPoints);
            }

            if (current != vigra::Point2D(-10, -10)) {
                for (int i = 0; i < 4; i++) {
                    score = 0;
                    scoreIsBetter = false;
                    pushToList = false;
                    neighbour = list[i];

                    //visited during an earlier sub-cut, ignore
                    if(visited.find(neighbour) != visited.end()) {
                        continue;
                    }

                    if (neighbour == vigra::Point2D(-20, -20) ||
                        (neighbour != vigra::Point2D(-1, -1) &&
                         neighbour != vigra::Point2D(-10, -10) &&
                         (*img)[neighbour(1, 1)] == zeroVal)) {
                        if (neighbour == vigra::Point2D(-20, -20)) {
                            score = (*img)[current] + getEdgeWeight(i, current, img, true, bounds);
                        } else {
                            if (i % 2 == 0) {
                                gradientA = std::abs(gradientY[current / 2]);
                                gradientB = std::abs(gradientY[neighbour / 2]);
                            } else {
                                gradientA = std::abs(gradientX[current / 2]);
                                gradientB = std::abs(gradientX[neighbour / 2]);
                            }

                            if (gradientA + gradientB > 0) {
                                score =
                                    (*img)[current] +
                                    getEdgeWeight(i, current, img, false, bounds) * (gradientA + gradientB);
                            } else {
                                score = (*img)[current] + getEdgeWeight(i, current, img, false, bounds);
                            }
                        }

                        if (neighbour == vigra::Point2D(-20, -20) && !destOpen) {
                            pushToList = true;
                            destOpen = true;
                            scoreIsBetter = true;
                        } else if (neighbour != vigra::Point2D(-20, -20) &&
                                   ((*img)[neighbour(1, 1)] & BIT_MASK_OPEN) == 0) {
                            pushToList = true;
                            (*img)[neighbour(1, 1)] += BIT_MASK_OPEN;
                            scoreIsBetter = true;
                        } else if ((neighbour == vigra::Point2D(-20, -20) && score < totalScore) ||
                                   (neighbour != vigra::Point2D(-20, -20) && score < (*img)[neighbour])) {
                            scoreIsBetter = true;
                        }

                        if (scoreIsBetter) {
                            if (neighbour == vigra::Point2D(-20, -20)) {
                                totalScore = score;
                                destNeighbour = current;
                            } else {
                                (*img)[neighbour(1, 1)] &= BIT_MASK_OPEN;
                                (*img)[neighbour(1, 1)] += i;
                                (*img)[neighbour(1, 1)] ^= BIT_MASK_OPDIR;
                                (*img)[neighbour] = score;
                            }

                            if (pushToList) {
                                openset.push(neighbour);
                            }
                        }
                    }
                }
            } else {
                for (std::unordered_set<vigra::Point2D, pointHash>::iterator x = auxListBegin; x != auxListEnd; ++x) {
                    score = 0;
                    scoreIsBetter = false;
                    pushToList = false;
                    neighbour = *x;
                    if (neighbour != vigra::Point2D(-1, -1) && (*img)[neighbour(1, 1)] == zeroVal) {
                        score = 0;
                        if (((*img)[neighbour(1, 1)] & BIT_MASK_OPEN) == 0) {
                            pushToList = true;
                            (*img)[neighbour(1, 1)] += BIT_MASK_OPEN;
                            scoreIsBetter = true;
                        } else if (score < (*img)[neighbour]) {
                            scoreIsBetter = true;
                        }

                        if (scoreIsBetter) {
                            (*img)[neighbour(1, 1)] &= BIT_MASK_OPEN;
                            (*img)[neighbour] = score;
                            if (pushToList) {
                                openset.push(neighbour);
                            }
                        }
                    }
                }
            }
        }
#ifdef DEBUG_GRAPHCUT
        std::cout << "Graphcut failed after visiting " << iterCount << " nodes" << std::endl;
#endif
        return {};
    }


    vigra::Point2D convertFromDual(const vigra::Point2D& dualPixel)
    {
        const int stride = 2;
        return vigra::Point2D((dualPixel.x - 1) / stride, (dualPixel.y - 1) / stride);
    }


	// given the dimensions of a rectangle and the coords of a point, find the
	// edge closest to the point. 0 -> North, 1 -> East, 2 -> South, 3 -> West
    uint8_t closestEdge(const vigra::Diff2D dim, const vigra::Point2D point)
    {
        const vigra::Diff2D toLowerRight = dim - point;
        uint8_t closest = 0;
        int dist = point.y;
        if (toLowerRight.x < dist) {
            closest = 1;
            dist = toLowerRight.x;
        }

        if (toLowerRight.y < dist) {
            closest = 2;
            dist = toLowerRight.y;
        }

        if (point.x < dist) {
            closest = 3;
        }
        return closest;
    }


	// We walk along a seam line and insert all points directly to the left and
	// to the right of it into two sets 'left' and 'right'.  We extend the
	// seamline at both ends and add further neighbouring points into the sets.
	// Precondition: Adjacent points in the seam line are expected to be
	// neighbours (left, right, up, down); duplicate points are not permitted,
	// backtracking is not permitted, ie, one point may not have two equal
	// neighbours.
    void dividePath(const std::vector<vigra::Point2D>& cut,
                    std::unordered_set<vigra::Point2D, pointHash>* left,
                    std::unordered_set<vigra::Point2D, pointHash>* right,
                    const vigra::Rect2D& iBB)
    {
        vigra::Point2D previous;
        vigra::Point2D current;
        vigra::Point2D next;
        vigra::Point2D endIterPoint;
        uint8_t closest = 0;
        vigra::Diff2D dim(iBB.lowerRight() - iBB.upperLeft());
        std::vector<vigra::Point2D>::const_iterator previousDual;
        std::vector<vigra::Point2D>::const_iterator nextDual;

        for (std::vector<vigra::Point2D>::const_iterator currentDual = cut.cbegin(), nextDual = cut.cbegin();
             currentDual != cut.cend();
             ++currentDual) {

            current = convertFromDual(*currentDual);

            if (nextDual != cut.cend()) {
                next = convertFromDual(*nextDual);
            }

            if (currentDual == cut.cbegin()) {
                ++nextDual;
                next = convertFromDual(*nextDual);
                closest = closestEdge(dim, current);

                switch (closest) {
                case 0:
                    right->insert(current(0, 0));
                    left->insert(current(1, 0));
                    break;
                case 1:
                    left->insert(current(1, 1));
                    right->insert(current(1, 0));
                    break;
                case 2:
                    left->insert(current(0, 1));
                    right->insert(current(1, 1));
                    break;
                case 3:
                    right->insert(current(0, 1));
                    left->insert(current(0, 0));
                    break;
                default:
#ifdef DEBUG_GRAPHCUT
                    std::cout << "path dividing error" << std::endl;
#endif
                    break;
                }

                uint8_t previousDir;

                if (next.x == current.x) {
                    if (next.y < current.y) {
                        previousDir = 0;
                    } else {
                        previousDir = 2;
                    }
                } else {
                    if (next.x > current.x) {
                        previousDir = 1;
                    } else {
                        previousDir = 3;
                    }
                }

                switch (closest) {
                case 0:
                    switch (previousDir) {
                    case 2:
                        right->insert(current(0, 1));
                        left->insert(current(1, 1));
                        break;
                    case 1:
                        right->insert(current(0, 1));
                        right->insert(current(1, 1));
                        break;
                    case 3:
                        left->insert(current(0, 1));
                        left->insert(current(1, 1));
                        break;
                    case 0:
                        left->insert(current(0, 0));
                        right->insert(current(1, 0));
                        break;
                    default:
#ifdef DEBUG_GRAPHCUT
                        std::cout << "path dividing error" << std::endl;
#endif
                        break;
                    }
                    break;

                case 1:
                    switch (previousDir) {
                    case 0:
                        left->insert(current(0, 0));
                        left->insert(current(0, 1));
                        break;
                    case 2:
                        right->insert(current(0, 0));
                        right->insert(current(0, 1));
                        break;
                    case 3:
                        right->insert(current(0, 0));
                        left->insert(current(0, 1));
                        break;
                    case 1:
                        right->insert(current(1, 1));
                        left->insert(current(1, 0));
                        break;
                    default:
#ifdef DEBUG_GRAPHCUT
                        std::cout << "path dividing error" << std::endl;
#endif
                        break;
                    }
                    break;

                case 2:
                    switch (previousDir) {
                    case 0:
                        left->insert(current);
                        right->insert(current(1, 0));
                        break;
                    case 1:
                        left->insert(current);
                        left->insert(current(1, 0));
                        break;
                    case 3:
                        right->insert(current);
                        right->insert(current(1, 0));
                        break;
                    case 2:
                        left->insert(current(1, 1));
                        right->insert(current(0, 1));
                        break;
                    default:
#ifdef DEBUG_GRAPHCUT
                        std::cout << "path dividing error" << std::endl;
#endif
                        break;
                    }
                    break;

                case 3:
                    switch (previousDir) {
                    case 2:
                        left->insert(current(1, 0));
                        left->insert(current(1, 1));
                        break;
                    case 0:
                        right->insert(current(1, 0));
                        right->insert(current(1, 1));
                        break;
                    case 1:
                        right->insert(current(1, 1));
                        left->insert(current(1, 0));
                        break;
                    case 3:
                        right->insert(current(0, 0));
                        left->insert(current(0, 1));
                        break;
                    default:
#ifdef DEBUG_GRAPHCUT
                        std::cout << "path dividing error" << std::endl;
#endif
                        break;
                    }
                    break;
                }

                switch (closest) {
                case 0:
                    endIterPoint = current;
                    while (endIterPoint.y + iBB.upperLeft().y > -2) {
                        endIterPoint.y--;
                        left->insert(endIterPoint(1, 0));
                        right->insert(endIterPoint);
                    }
                    break;
                case 1:
                    endIterPoint = current;
                    while (endIterPoint.x < iBB.lowerRight().x + 2) {
                        endIterPoint.x++;
                        left->insert(endIterPoint(0, 1));
                        right->insert(endIterPoint);
                    }
                    break;
                case 2:
                    endIterPoint = current;
                    while (endIterPoint.y < iBB.lowerRight().y + 2) {
                        endIterPoint.y++;
                        left->insert(endIterPoint);
                        right->insert(endIterPoint(1, 0));
                    }
                    break;
                case 3:
                    endIterPoint = current;
                    while (endIterPoint.x > -2) {
                        endIterPoint.x--;
                        left->insert(endIterPoint);
                        right->insert(endIterPoint(0, 1));
                    }
                    break;
                default:
#ifdef DEBUG_GRAPHCUT
                    std::cout << "path dividing error" << std::endl;
#endif
                    break;

                }
            } else {
                uint8_t previousDir;
                uint8_t currentDir;

                if (previous.x == current.x) {
                    if (previous.y > current.y) {
                        previousDir = 0;
                    } else {
                        previousDir = 2;
                    }
                } else {
                    if (previous.x < current.x) {
                        previousDir = 1;
                    } else {
                        previousDir = 3;
                    }
                }

                previousDir <<= 2;

                if (nextDual == cut.cend()) {
                    closest = closestEdge(dim, current);
                    currentDir = closest;
                } else if (next.x == current.x) {
                    if (next.y < current.y) {
                        currentDir = 0;
                    } else {
                        currentDir = 2;
                    }
                } else {
                    if (next.x > current.x) {
                        currentDir = 1;
                    } else {
                        currentDir = 3;
                    }
                }

                switch (previousDir + currentDir) {
                case 0:         // top -> top
                    left->insert(current);
                    right->insert(current(1, 0));
                    left->insert(current(0, 1));
                    right->insert(current(1, 1));
                    break;
                case 1:         // top -> right
                    left->insert(current);
                    left->insert(current(1, 0));
                    left->insert(current(0, 1));
                    right->insert(current(1, 1));
                    break;
                case 3:         // top -> left
                    right->insert(current);
                    right->insert(current(1, 0));
                    left->insert(current(0, 1));
                    right->insert(current(1, 1));
                    break;
                case 4:         // right->top
                    left->insert(current);
                    right->insert(current(1, 0));
                    right->insert(current(0, 1));
                    right->insert(current(1, 1));
                    break;
                case 5:         // right->right
                    left->insert(current);
                    left->insert(current(1, 0));
                    right->insert(current(0, 1));
                    right->insert(current(1, 1));
                    break;
                case 6:         // right->bottom
                    left->insert(current);
                    left->insert(current(1, 0));
                    right->insert(current(0, 1));
                    left->insert(current(1, 1));
                    break;
                case 9:         // bottom->right
                    right->insert(current);
                    left->insert(current(1, 0));
                    right->insert(current(0, 1));
                    right->insert(current(1, 1));
                    break;
                case 10:        // bottom->bottom
                    right->insert(current);
                    left->insert(current(1, 0));
                    right->insert(current(0, 1));
                    left->insert(current(1, 1));
                    break;
                case 11:        // bottom->left
                    right->insert(current);
                    left->insert(current(1, 0));
                    left->insert(current(0, 1));
                    left->insert(current(1, 1));
                    break;
                case 12:        // left->top
                    left->insert(current);
                    right->insert(current(1, 0));
                    left->insert(current(0, 1));
                    left->insert(current(1, 1));
                    break;
                case 14:        // left->bottom
                    right->insert(current);
                    right->insert(current(1, 0));
                    right->insert(current(0, 1));
                    left->insert(current(1, 1));
                    break;
                case 15:        // left->left
                    right->insert(current);
                    right->insert(current(1, 0));
                    left->insert(current(0, 1));
                    left->insert(current(1, 1));
                    break;
                case 2:         // top -> bottom
                case 7:         // right->left
                case 8:         // bottom->top
                case 13:        // left->right
                default:
#ifdef DEBUG_GRAPHCUT
                    std::cout << "path dividing error: two-point loop" << std::endl;
                    std::cout << current << std::endl;
#endif
                    break;
                }

                if (*currentDual == cut.back()) {
                    switch (closest) {
                    case 2:
                        endIterPoint = current;
                        switch (currentDir) {
                        case 1:
                            left->insert(current);
                            left->insert(current(1, 0));
                            right->insert(current(0, 1));
                            left->insert(current(1, 1));
                            break;
                        case 3:
                            right->insert(current);
                            right->insert(current(1, 0));
                            right->insert(current(0, 1));
                            left->insert(current(1, 1));
                            break;
                        }
                        while (endIterPoint.y < iBB.lowerRight().y + 2) {
                            endIterPoint.y++;
                            left->insert(endIterPoint(1, 0));
                            right->insert(endIterPoint);
                        }
                        break;
                    case 3:
                        endIterPoint = current;
                        switch (currentDir) {
                        case 0:
                            right->insert(current);
                            right->insert(current(1, 0));
                            left->insert(current(0, 1));
                            right->insert(current(1, 1));
                            break;
                        case 2:
                            right->insert(current);
                            left->insert(current(1, 0));
                            left->insert(current(0, 1));
                            left->insert(current(1, 1));
                            break;
                        }

                        while (endIterPoint.x > -2) {
                            endIterPoint.x--;
                            left->insert(endIterPoint(0, 1));
                            right->insert(endIterPoint);
                        }
                        break;
                    case 0:
                        endIterPoint = current;
                        switch (currentDir) {
                        case 1:
                            left->insert(current);
                            right->insert(current(1, 0));
                            right->insert(current(0, 1));
                            right->insert(current(1, 1));
                            break;
                        case 3:
                            left->insert(current);
                            right->insert(current(1, 0));
                            left->insert(current(0, 1));
                            left->insert(current(1, 1));
                            break;
                        }
                        while (endIterPoint.y + iBB.upperLeft().y > -2) {
                            endIterPoint.y--;
                            left->insert(endIterPoint);
                            right->insert(endIterPoint(1, 0));
                        }
                        break;
                    case 1:
                        endIterPoint = current;
                        switch (currentDir) {
                        case 0:
                            left->insert(current);
                            left->insert(current(1, 0));
                            left->insert(current(0, 1));
                            right->insert(current(1, 1));
                            break;
                        case 2:
                            right->insert(current);
                            left->insert(current(1, 0));
                            right->insert(current(0, 1));
                            right->insert(current(1, 1));
                            break;
                        }
                        while (endIterPoint.x < iBB.lowerRight().x + 2) {
                            endIterPoint.x++;
                            left->insert(endIterPoint);
                            right->insert(endIterPoint(0, 1));
                        }
                        break;
                    default:
#ifdef DEBUG_GRAPHCUT
                        std::cout << "path dividing error" << std::endl;
#endif
                        break;
                    }
                }
            }

            if (nextDual != cut.cend()) {
                ++nextDual;
            }

            previous = current;
            previousDual = currentDual;
        }
    }


    template <class DestImageIterator, class DestAccessor,
              class MaskImageIterator, class MaskAccessor, class MaskPixelType>
    void
    processCutResults(MaskImageIterator mask1_upperleft, MaskImageIterator mask1_lowerright, MaskAccessor ma1,
                      MaskImageIterator mask2_upperleft, MaskAccessor ma2,
                      DestImageIterator dest_upperleft, DestAccessor da,
                      const std::vector<std::vector<vigra::Point2D>>& totalDualPath, const vigra::Rect2D& iBB)
    {
        const vigra::Diff2D size = iBB.lowerRight() - iBB.upperLeft();

        IMAGETYPE<MaskPixelType> finalmask(size);
        IMAGETYPE<MaskPixelType> tempImg(size);

        typedef vigra::UInt8 BasePixelType;
        typedef vigra::NumericTraits<BasePixelType> BasePixelTraits;
        typedef vigra::NumericTraits<MaskPixelType> MaskPixelTraits;

        std::unordered_set<vigra::Point2D, pointHash> pixelsLeftOfCut;
        std::unordered_set<vigra::Point2D, pointHash> pixelsRightOfCut;

        for (const auto& dualPath : totalDualPath) {
            dividePath(dualPath, &pixelsLeftOfCut, &pixelsRightOfCut, iBB);
        }

#ifdef DEBUG_GRAPHCUT
        vigra::omp::combineTwoImages(srcIterRange(vigra::Diff2D(), size),
                                     vigra::srcIter(finalmask.upperLeft()),
                                     vigra::destIter(tempImg.upperLeft()),
                                     CutPixelsFunctor<MaskPixelType>(&pixelsLeftOfCut, &pixelsRightOfCut));
        exportImage(srcImageRange(tempImg), vigra::ImageExportInfo("./debug/process_cut_1_seam_pixels.tif").setPixelType("UINT8"));
#endif

        vigra::transformImage(srcIterRange(vigra::Diff2D(), size), vigra::destIter(tempImg.upperLeft()),
                              OutputLabelingFunctor<MaskPixelType>(&pixelsLeftOfCut, &pixelsRightOfCut, iBB.upperLeft()));

        // labels areas that belong to left/right images
        // adds a 1-pixel border to catch any area that is cut off by the seam
        vigra::ArrayOfRegionStatistics<vigra::SeedRgDirectValueFunctor<float> > stats(3);

        vigra::seededRegionGrowing(srcImageRange(tempImg), srcImage(tempImg), destImage(finalmask), stats);

        const vigra::triple<typename IMAGETYPE<MaskPixelType>::Iterator, typename IMAGETYPE<MaskPixelType>::Iterator,
                            typename IMAGETYPE<MaskPixelType>::Accessor> finalmaskSrcRange =
            vigra::srcIterRange(finalmask.upperLeft() + vigra::Diff2D(1, 1), finalmask.lowerRight() - vigra::Diff2D(1, 1));
        const vigra::pair<typename IMAGETYPE<MaskPixelType>::Iterator, typename IMAGETYPE<MaskPixelType>::Accessor> finalmaskDest =
            vigra::destIter(finalmask.upperLeft() + vigra::Diff2D(1, 1));

#ifdef DEBUG_GRAPHCUT
        exportImage(srcImageRange(tempImg), vigra::ImageExportInfo("./debug/process_cut_2_seam_labels.tif").setPixelType("UINT8"));
        exportImage(finalmaskSrcRange, vigra::ImageExportInfo("./debug/process_cut_3_segments.tif").setPixelType("UINT8"));
#endif

        long colorSum = 0;
        long count = 0;
        CountFunctor<MaskPixelType> countFunctor(&colorSum, &count);

        inspectTwoImages(finalmaskSrcRange,
                         vigra::srcIter(dest_upperleft + iBB.upperLeft(), da), countFunctor);

        // if colorSum < half the pixels labeled as LABEL_LEFT in finalmask should be white
        if (colorSum < count / 2) {
            transformImage(finalmaskSrcRange, finalmaskDest,
                           ifThenElse(Arg1() == Param(LABEL_LEFT),
                                      Param(BasePixelTraits::zero()),
                                      Param(BasePixelTraits::max())));
        } else {
            transformImage(finalmaskSrcRange, finalmaskDest,
                           ifThenElse(Arg1() == Param(LABEL_LEFT),
                                      Param(BasePixelTraits::max()),
                                      Param(BasePixelTraits::zero())));
        }

#ifdef DEBUG_GRAPHCUT
        exportImage(finalmaskSrcRange, vigra::ImageExportInfo("./debug/process_cut_4_final_precopy.tif").setPixelType("UINT8"));
#endif

        vigra::omp::combineTwoImages(vigra_ext::apply(iBB, vigra::srcIterRange(mask1_upperleft, mask1_lowerright, ma1)),
                                     vigra_ext::apply(iBB, vigra::srcIter(mask2_upperleft, ma2)), destImage(tempImg),
                                     ifThenElse(Arg1() && Arg2(),
                                                Param(MaskPixelTraits::max()),
                                                Param(MaskPixelTraits::zero())));

        vigra::copyImageIf(finalmaskSrcRange, srcImage(tempImg),
                           vigra::destIter(dest_upperleft + iBB.upperLeft(), da));

#ifdef DEBUG_GRAPHCUT
        exportImage(srcIterRange(dest_upperleft + iBB.upperLeft(), dest_upperleft + iBB.upperLeft() + size), vigra::ImageExportInfo("./debug/process_cut_5_final_postcopy.tif").setPixelType("UINT8"));
#endif

    }


#ifdef OLD_VERSION
    // run graph-cut on all requested point pairs and concatinate the result
    template <class GraphPixelType, class GradientPixelType, class MaskPixelType, class BasePixelType>
    void graphCutSegments(const std::vector<vigra::Point2D>& intermediatePointList,
                          const IMAGETYPE<GraphPixelType>& graphImg,
                          IMAGETYPE<GraphPixelType>& intermediateGraphImg,
                          const IMAGETYPE<GradientPixelType>& gradientX,
                          const IMAGETYPE<GradientPixelType>& gradientY,
                          const vigra::Diff2D graphsize,
                          std::vector<vigra::Point2D>& totalDualPath) {
        // a set of points to keep visited points for subsequent graph-cut runs
        std::unordered_set<vigra::Point2D, pointHash> visited;
        vigra::Point2D intermediatePoint;

        // find optimal cuts in dual graph
        for (auto i = intermediatePointList.cbegin(); i != intermediatePointList.cend(); ++i) {
            if (i == intermediatePointList.cbegin()) {
                intermediatePoint = *i;
                continue;
            }

            CheckpointPixels srcDestPoints;
            srcDestPoints.top.insert(intermediatePoint);
            srcDestPoints.bottom.insert(*i);

#ifdef DEBUG_GRAPHCUT
            std::cout << "Running graph-cut: " << intermediatePoint << ":" << *i << std::endl;
#endif

            const std::vector<vigra::Point2D> dualPath = A_star<IMAGETYPE<GraphPixelType>, IMAGETYPE<GradientPixelType>, BasePixelType>
                (vigra::Point2D(-10, -10), vigra::Point2D(-20, -20), &intermediateGraphImg, gradientX,
                 gradientY, graphsize - vigra::Diff2D(1, 1), &srcDestPoints, visited);

            visited.insert(dualPath.cbegin(), dualPath.cend());

            for (auto j = dualPath.crbegin(); j < dualPath.crend(); j++) {
                if ((j == dualPath.crbegin() && totalDualPath.empty()) || j != dualPath.crbegin()) {
                    totalDualPath.push_back(*j);
                }
            }

            vigra::copyImage(srcImageRange(graphImg), destImage(intermediateGraphImg));
            intermediatePoint = *i;
        }
    }

#else
    template <class ImageType, class GradientImageType, class MaskPixelType>
    void graphCutSegments(const std::vector<std::vector<SeamSegment>>& seamLines,
                          const ImageType& graphImg,
                          ImageType& intermediateGraphImg,
                          const GradientImageType& gradientX,
                          const GradientImageType& gradientY,
                          const vigra::Diff2D graphsize,
                          std::vector<std::vector<vigra::Point2D>>& totalDualPaths) {
        // a set of points to keep visited points for subsequent graph-cut runs
        std::unordered_set<vigra::Point2D, pointHash> visited;
        for (const auto& seamSegments : seamLines) {
            std::vector<vigra::Point2D> totalDualPath;
            for (const auto& seamSegment : seamSegments) {

                if (seamSegment.isOverlap_) {
                    const auto [segmentFront, segmentBack] = seamSegment.endPoints_;
#ifdef DEBUG_GRAPHCUT
                    std::cout << "Running graph-cut: " << segmentFront << ":" << segmentBack << std::endl;
#endif

                    CheckpointPixels srcDestPoints;
                    srcDestPoints.top.insert(segmentFront);
                    srcDestPoints.bottom.insert(segmentBack);

                    const auto dualPath = A_star<ImageType, GradientImageType, MaskPixelType>
                            (vigra::Point2D(-10, -10), vigra::Point2D(-20, -20), &intermediateGraphImg, gradientX,
                             gradientY, graphsize - vigra::Diff2D(1, 1), &srcDestPoints, visited);

#ifdef DEBUG_GRAPHCUT
                    exportImage(srcImageRange(intermediateGraphImg), vigra::ImageExportInfo(("./debug/diff3.tif").c_str()).setPixelType("UINT8"));
#endif

                    // reset working image
                    vigra::copyImage(srcImageRange(graphImg), destImage(intermediateGraphImg));

                    if (dualPath.empty()) {
                        continue;
                    }
                    visited.insert(dualPath.begin(), dualPath.end());

                    // A_star emits the dual path in reverse order, and we don't want to duplicate the segment joints.
                    const auto copy_begin = totalDualPath.empty() ? dualPath.crbegin() : dualPath.crbegin() + 1;
                    totalDualPath.insert(totalDualPath.end(), copy_begin, dualPath.crend());
                }
                else {
#ifdef DEBUG_GRAPHCUT
                    std::cout << "Copying nft path of length " << seamSegment.dualPath_.size() << std::endl;
#endif
                    const auto copy_begin = totalDualPath.empty() ? seamSegment.dualPath_.cbegin() : seamSegment.dualPath_.cbegin() + 1;
                    totalDualPath.insert(totalDualPath.end(), copy_begin, seamSegment.dualPath_.cend());
                }
            }
            if (!totalDualPath.empty()) {
                totalDualPaths.push_back(std::move(totalDualPath));
            }
        }
    }
#endif


    /* Graph-cut
     * implementation of an algorithm based on an article by:
     * V.Kwatra, A.Schoedl, I.Essa, G.Turk, A.Bobick
     * "Graphcut Textures: Image and Video Synthesis Using Graph Cuts"
     *
     * The algorithm finds the best seam between two images using a graph-based approach.
     *
     * Min-cost pathfinding is based on using the initial image graph's dual graph
     */

    template <class SrcImageIterator, class SrcAccessor, class DestImageIterator,
              class DestAccessor, class MaskImageIterator, class MaskAccessor>
    void
    graphCut(SrcImageIterator src1_upperleft, SrcImageIterator src1_lowerright, SrcAccessor sa1,
             SrcImageIterator src2_upperleft, SrcAccessor sa2,
             DestImageIterator dest_upperleft, DestAccessor da,
             MaskImageIterator mask1_upperleft, MaskImageIterator mask1_lowerright, MaskAccessor ma1,
             MaskImageIterator mask2_upperleft, MaskAccessor ma2,
             nearest_neighbor_metric_t norm, boundary_t boundary, const vigra::Rect2D& iBB)
    {
        typedef typename SrcAccessor::value_type SrcPixelType;
        typedef typename MaskAccessor::value_type MaskPixelType;

        typedef vigra::UInt8 BasePixelType;
        typedef float GradientPixelType;
        typedef vigra::NumericTraits<BasePixelType> BasePixelTraits;
        typedef typename BasePixelTraits::Promote BasePromotePixelType;
        typedef vigra::NumericTraits<BasePromotePixelType> BasePromotePixelTraits;
        typedef typename BasePromotePixelTraits::Promote GraphPixelType;

        const vigra::Diff2D size = src1_lowerright - src1_upperleft;
#ifdef DEBUG_GRAPHCUT
        const vigra::Diff2D masksize = mask1_lowerright - mask1_upperleft;
#endif

        IMAGETYPE<BasePixelType> intermediateImg(size);
        IMAGETYPE<BasePromotePixelType> intermediateGraphImg(size + size + vigra::Diff2D(1, 1));
        IMAGETYPE<BasePromotePixelType> gradientPreConvolve(size);
        IMAGETYPE<GradientPixelType> gradientX(size);
        IMAGETYPE<GradientPixelType> gradientY(size);
        IMAGETYPE<GraphPixelType> graphImg(size + size + vigra::Diff2D(1, 1));

        const vigra::Diff2D graphsize = graphImg.lowerRight() - graphImg.upperLeft();
        const vigra::Rect2D gBB(vigra::Point2D(1, 1), vigra::Size2D(graphsize));

        vigra::Kernel2D<BasePromotePixelType> edgeWeightKernel;

        edgeWeightKernel.initExplicitly(vigra::Diff2D(-1, -1), vigra::Diff2D(1, 1)) =  // upper left and lower right
            0, 1, 0,
            1, 1, 1,
            0, 1, 0;
        edgeWeightKernel.setBorderTreatment(vigra::BORDER_TREATMENT_CLIP);
        vigra::Kernel1D<float> gradientKernel;
        gradientKernel.initSymmetricGradient();

        // gradient images calculation
        transformImage(src1_upperleft, src1_lowerright, sa1,
                       gradientPreConvolve.upperLeft(), gradientPreConvolve.accessor(),
                       MapFunctor<SrcPixelType, BasePixelType>());
        transformImage(src2_upperleft, src2_upperleft + size, sa2,
                       intermediateImg.upperLeft(), intermediateImg.accessor(),
                       MapFunctor<SrcPixelType, BasePixelType>());
        vigra::omp::combineTwoImages(srcImageRange(gradientPreConvolve),
                                     srcImage(intermediateImg),
                                     destImage(gradientPreConvolve),
                                     Arg1() + Arg2());

        // computing image gradient for a better cost function
        vigra::separableConvolveX(srcImageRange(gradientPreConvolve),
                                  destImage(gradientX),
                                  vigra::kernel1d(gradientKernel));
        vigra::separableConvolveY(srcImageRange(gradientPreConvolve),
                                  destImage(gradientY),
                                  vigra::kernel1d(gradientKernel));

        // difference image calculation
        switch (PixelDifferenceFunctor)
        {
        case HueLuminanceMaxDifference:
            vigra::omp::combineTwoImages(src1_upperleft, src1_lowerright, sa1,
                                         src2_upperleft, sa2,
                                         intermediateImg.upperLeft(), intermediateImg.accessor(),
                                         MaxHueLuminanceDifferenceFunctor<SrcPixelType, BasePixelType>
                                         (LuminanceDifferenceWeight, ChrominanceDifferenceWeight));
            break;
        case DeltaEDifference:
            vigra::omp::combineTwoImages(src1_upperleft, src1_lowerright, sa1,
                                         src2_upperleft, sa2,
                                         intermediateImg.upperLeft(), intermediateImg.accessor(),
                                         DeltaEPixelDifferenceFunctor<SrcPixelType, BasePixelType>
                                         (LuminanceDifferenceWeight, ChrominanceDifferenceWeight));
            break;
        default:
            NEVER_REACHED("switch control expression \"PixelDifferenceFunctor\" out of range");
        }

        // masking overlap region borders
        vigra::omp::combineThreeImages(vigra_ext::apply(iBB, vigra::srcIterRange(mask1_upperleft, mask1_lowerright, ma1)),
                                       vigra_ext::apply(iBB, vigra::srcIter(mask2_upperleft, ma2)),
                                       vigra::srcIter(intermediateImg.upperLeft(), intermediateImg.accessor()),
                                       vigra::destIter(intermediateImg.upperLeft(), intermediateImg.accessor()),
                                       ifThenElse(!(Arg1() & Arg2()), Param(BasePixelTraits::max()), Arg3()));

        // look for possible start and end points
#ifdef OLD_VERSION
        const auto intermediatePointList = findIntermediatePoints<MaskImageIterator, MaskAccessor, BasePixelType>
#else
        const auto segments = findSegments<MaskImageIterator, MaskAccessor, BasePixelType>
#endif
            (mask1_upperleft, mask1_lowerright, ma1,
             mask2_upperleft, ma2, dest_upperleft, da,
             norm, boundary, iBB);

        // in case something goes wrong with start/end point finding, returns regular nft image
#ifdef OLD_VERSION
        if (intermediatePointList.empty()) {
#else
        if (segments.empty()) {
#endif
            return;
        }

        // copying to a grid
        vigra::copyImage(srcImageRange(intermediateImg),
                         vigra_ext::stride(2, 2, vigra_ext::apply(gBB, destImage(intermediateGraphImg))));

        // calculating differences between pixels that are adjacent in the original image
        convolveImage(srcImageRange(intermediateGraphImg), destImage(graphImg), vigra::kernel2d(edgeWeightKernel));
        vigra::copyImage(srcImageRange(graphImg), destImage(intermediateGraphImg));

#ifdef DEBUG_GRAPHCUT
        exportImage(srcImageRange(intermediateImg), vigra::ImageExportInfo("./debug/diff.tif").setPixelType("UINT8"));
        exportImage(srcImageRange(intermediateGraphImg), vigra::ImageExportInfo("./debug/diff2.tif").setPixelType("UINT8"));
        exportImage(mask1_upperleft, mask1_lowerright, ma1, vigra::ImageExportInfo("./debug/mask1.tif").setPixelType("UINT8"));
        exportImage(mask2_upperleft, mask2_upperleft + masksize, ma2, vigra::ImageExportInfo("./debug/mask2.tif").setPixelType("UINT8"));
        exportImage(src1_upperleft, src1_lowerright, sa1, vigra::ImageExportInfo("./debug/src1.tif").setPixelType("UINT8"));
        exportImage(src2_upperleft, src2_upperleft + size, sa2, vigra::ImageExportInfo("./debug/src2.tif").setPixelType("UINT8"));
        exportImage(srcImageRange(gradientX), vigra::ImageExportInfo("./debug/gradx.tif").setPixelType("UINT8"));
        exportImage(srcImageRange(gradientY), vigra::ImageExportInfo("./debug/grady.tif").setPixelType("UINT8"));
        exportImage(srcImageRange(graphImg), vigra::ImageExportInfo("./debug/graph.tif").setPixelType("UINT8"));
#endif

#ifdef OLD_VERSION
        std::vector<std::vector<vigra::Point2D>> totalDualPaths(1);
        graphCutSegments<GraphPixelType, GradientPixelType, MaskPixelType, BasePixelType>
            (intermediatePointList, graphImg, intermediateGraphImg, gradientX, gradientY, graphsize, totalDualPaths[0]);
#else
        std::vector<std::vector<vigra::Point2D>> totalDualPaths;
        graphCutSegments<IMAGETYPE<GraphPixelType>, IMAGETYPE<GradientPixelType>, BasePixelType>
            (segments, graphImg, intermediateGraphImg, gradientX, gradientY, graphsize, totalDualPaths);
#endif

        processCutResults<DestImageIterator, DestAccessor, MaskImageIterator, MaskAccessor, MaskPixelType>
            (mask1_upperleft, mask1_lowerright, ma1, mask2_upperleft, ma2,
             dest_upperleft, da, totalDualPaths, iBB);
    }
} /* namespace enblend */


#endif  /* GRAPHCUT_H */


// Local Variables:
// mode: c++
// End:
